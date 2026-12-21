"""Frozen comparison and private certificate regeneration, no downloads."""

import os

for v in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[v] = "1"

from collections import Counter
import argparse
from datetime import datetime, timezone
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

START = time.monotonic()
import numpy as np
import psutil
import scipy

import cohort
import local
import replay as ex
import second
import solver

BASE = solver.HERE
PUBLIC = BASE / "receipts"
PRIVATE = BASE / "cache"
PLAN = BASE.parent / "plans/reciprocal-disks"
CLOCK = psutil.Process()


def now():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def usage():
    mem = CLOCK.memory_info()
    return dict(
        cpu=time.process_time(),
        wall=time.monotonic() - START,
        peak=max(mem.rss, getattr(mem, "peak_wset", 0)),
    )


def guard():
    u = usage()
    if u["cpu"] > 1770 or u["peak"] > 1.35 * 2**30:
        raise RuntimeError("resource stop")
    if (BASE.parent / "PAUSE").exists():
        raise RuntimeError("protected timing window")


def fingerprint():
    names = [
        "replay.py",
        "second.py",
        "solver.py",
        "local.py",
        "tests.py",
        "pilot.py",
        "cohort.py",
        "PROTOCOL.md",
        "receipts/examples.json",
    ]
    files = [BASE / p for p in names] + [PLAN / "plan.json", PLAN / "plan.lock.json"]
    files.extend(sorted(cohort.BASE.glob("*.py")))
    files.extend(sorted((cohort.BASE / "receipts").glob("avx_labels_*.npz")))
    files.extend([cohort.BASE / "sources.csv", cohort.BASE / "certificates.json"])
    return {
        p.relative_to(BASE.parent).as_posix(): hashlib.sha256(
            p.read_bytes()
        ).hexdigest()
        for p in files
    }


def store(path, value, exclusive=True):
    path.parent.mkdir(exist_ok=True, parents=True)
    raw = (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    if len(raw) > 48 * 2**20:
        raise ValueError("unexpected evidence size")
    if exclusive:
        with path.open("xb") as f:
            f.write(raw)
    else:
        tmp = path.with_suffix(".partial")
        tmp.write_bytes(raw)
        tmp.replace(path)


def with_delta(rec, shift):
    return dict(rec, delta=str(F(rec["delta"]) + shift))


def rebound(rec, p):
    return dict(p, bind=ex.digest(rec))


def wider(rec, p):
    if p["label"] not in ("clear", "short", "both"):
        return False
    try:
        # Fits for every nearby input. Opposite points need only the lower
        # radius. Excluding the entire circle needs the upper radius.
        lo = ex.Instance.from_record(with_delta(rec, -cohort.BAND))
        for point in p["points"]:
            ex.witness(lo, point)
        if p["label"] != "both":
            hi = with_delta(rec, cohort.BAND)
            ex.check(hi, rebound(hi, p))
            second.audit(hi, rebound(hi, p))
        return True
    except (ValueError, ArithmeticError):
        return False


def safe_time(fn):
    c, w = time.process_time(), time.monotonic()
    value = fn()
    return value, (time.process_time() - c, time.monotonic() - w)


def counts(rows):
    return dict(Counter(r["label"] for r in rows))


def load_margin(record):
    """Stronger two-contraction bound supplied by the independent reviewer."""
    s = ex.Instance.from_record(record)
    if not ex.below(s.S, F(1), False):
        return None
    h = ex.reflection(s.S, s.g)
    v = s.g.sq()
    t = s.tau2
    r = s.delta**2 * (1 - v * h) * (1 - v * t) / (1 - v) ** 2
    q = h + t - r
    return ("clear" if h < t else "short") if q > 0 and q * q > 4 * h * t else "open"


def summary(rows):
    sig = counts(rows)
    stable = [r for r in rows if r["label"] in ("clear", "short")]
    conflicts = [r["id"] for r in rows if r["conflict"]]
    return dict(
        n=len(rows),
        files=len({r["member"] for r in rows}),
        counts=sig,
        stable=len(stable),
        resolved=len(stable) + sig.get("both", 0),
        stable_files=len({p["member"] for p in stable}),
        passive_centers=sum(r["lip"] is not None for r in rows),
        lipschitz=sum(r["lip"] in ex.POINTS for r in rows),
        stable_beyond_all=sum(
            (not r["prior"]["final"]) and r["lip"] not in ex.POINTS for r in stable
        ),
        stable_beyond_scalar=sum(not r["prior"]["final"] for r in stable),
        stable_beyond_scalar_files=len(
            {p["member"] for p in stable if not p["prior"]["final"]}
        ),
        prior_scalar=sum(r["prior"]["final"] for r in rows),
        prior_disks=sum(r["prior"]["passive"] for r in rows),
        prior_half=sum(r["prior"]["half"] for r in rows),
        direct_pairs=sum(r["local"] for r in rows),
        direct_only=sum(r["local"] and r["label"] == "open" for r in rows),
        barrier_only=sum(not r["local"] and r["label"] == "both" for r in rows),
        native=sum(r["native"] for r in rows),
        roundoff=sum(r["roundoff"] for r in rows),
        cuts=dict(Counter(str(r["stats"]["cuts"]) for r in stable)),
        routes=dict(Counter(r["stats"]["route"] for r in rows)),
        errors=sum(bool(r["error"]) for r in rows),
        conflicts=conflicts,
    )


def compare(case, primary):
    r, orig = case["input"], case["native"]
    ancillary = None
    error = []
    initial = ex.package(r, "open", [], [])
    status = dict(steps=0, cuts=0, route="open")
    p = initial
    effort = 0
    native = False
    wide = False
    intervals = 0
    cost = {}
    if primary:
        try:
            (ancillary, effort), cost["direct"] = safe_time(lambda: local.solve(r))
            if ancillary is not None:
                second.audit(r, ancillary)
        except Exception as e:
            error.append("direct-" + type(e).__name__)
            ancillary = None
    try:
        (p, status), cost["propose"] = safe_time(lambda: solver.solve(r))
        verify_start = (time.process_time(), time.monotonic())
        ex.check(r, p)
        intervals = second.audit(r, p)
        if p["label"] != "open":
            q = rebound(orig, p)
            ex.check(orig, q)
            second.audit(orig, q)
            native = True
        wide = wider(r, p)
        cost["independent"] = (
            time.process_time() - verify_start[0],
            time.monotonic() - verify_start[1],
        )
    except Exception as e:
        error.append("main-" + type(e).__name__)
        p = initial
    label = p["label"]
    prior = case["prior"]
    lip = load_margin(r)
    conflict = False
    if primary:
        conflict = (
            label == "empty"
            or (
                lip in ex.POINTS
                and (label not in (lip, "open") or ancillary is not None)
            )
            or (label in ex.POINTS and ancillary is not None)
            or (prior["final"] and (label == "both" or ancillary is not None))
            or (prior["all_clear"] and label == "short")
            or (prior["all_fail"] and label == "clear")
        )
    elif label != "open" and case["expect"] != label:
        conflict = True
    report = {
        k: case[k]
        for k in (
            "id",
            "index",
            "family",
            "load",
            "radius",
            "member",
            "positive_row",
            "expect",
            "prior",
        )
    }
    report.update(
        lip=lip,
        input_sha256=ex.digest(r),
        label=label,
        local=ancillary is not None,
        iterations=effort,
        stats=status,
        native=native,
        roundoff=wide,
        dyadic_intervals=intervals,
        conflict=bool(conflict),
        error=error,
    )
    private = dict(id=case["id"], input=r, proof=p, local=ancillary)
    return report, private, cost


def run(root, check):
    begin = now()
    guard()
    frozen = ex.load_json(PUBLIC / "protocol.json")
    assert frozen["files"] == fingerprint(), "frozen source changed"
    (selection, meta), basecost = safe_time(lambda: cohort.make(root, guard))
    print(
        "Cohort",
        meta["primary_files"],
        meta["counts"],
        "control reconstruction",
        basecost,
        flush=True,
    )
    raw = {}
    out = dict(data=meta, lock_sha256=ex.digest(frozen))
    timing = {}
    sample = PRIVATE / "pilot-partial.jsonl"
    PRIVATE.mkdir(exist_ok=True)
    with sample.open("w", encoding="utf-8", newline="\n") as f:
        for name in ("rows", "controls"):
            raw[name] = []
            out[name] = []
            group_costs = timing[name] = dict()
            for j, case in enumerate(selection[name]):
                guard()
                report, detail, cost = compare(case, name == "rows")
                out[name].append(report)
                raw[name].append(detail)
                f.write(json.dumps(report, sort_keys=True) + "\n")
                f.flush()
                for metric, pair in cost.items():
                    old = group_costs.get(metric, [0.0, 0.0])
                    group_costs[metric] = [
                        x + y for x, y in zip(old, pair, strict=True)
                    ]
                if j % 25 == 0 or report["conflict"] or report["error"]:
                    print(
                        name,
                        j + 1,
                        counts(out[name]),
                        report["error"],
                        report["conflict"],
                        flush=True,
                    )
    rows = out["rows"]
    assert len(rows) == 213
    for field in ("family", "load", "radius"):
        vals = [
            str(k)
            for k in (
                range(5) if field == "family" else sorted({r[field] for r in rows})
            )
        ]
        out["by_" + field] = {
            v: summary([r for r in rows if str(r[field]) == v]) for v in vals
        }
    out["by_test"] = {
        f"{z}ohm-{d}pct": summary(
            [r for r in rows if r["radius"] == d and r["load"] == z]
        )
        for z, d in cohort.REGIMES
    }
    s = out["summary"] = summary(rows)
    checks = out["controls"]
    c = out["coverage"] = dict(
        n=len(checks),
        agreements=sum(r["expect"] == r["label"] for r in checks),
        conflicts=sum(r["conflict"] for r in checks),
        errors=sum(bool(r["error"]) for r in checks),
        counts=counts(checks),
        files=len({r["member"] for r in checks}),
    )
    passed = (
        s["resolved"] >= 171
        and s["stable"] >= 20
        and not s["conflicts"]
        and not s["errors"]
        and c["agreements"] >= 100
        and not c["conflicts"]
        and not c["errors"]
        and s["native"] == s["resolved"]
    )
    out["pilot_pass"] = bool(passed)
    stamp = dict(
        started=begin,
        ended=now(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        colab_CU=0,
        paid=0,
        inventory_cpu_wall=basecost,
        times_cpu_wall=timing,
        **usage(),
    )
    store(PRIVATE / "pilot_proofs.json", raw, False)
    print("Primary", s, "Controls", c, "Pass", passed)
    if check:
        expected = ex.load_json(PUBLIC / "pilot.json")
        assert expected["lock_sha256"] == out["lock_sha256"]
        for field in ("rows", "controls"):
            for original, new in zip(expected[field], out[field], strict=True):
                for key in ("id", "input_sha256", "label", "conflict", "expect"):
                    assert original[key] == new[key], (
                        new["id"],
                        key,
                        original[key],
                        new[key],
                    )
        assert expected["pilot_pass"] == out["pilot_pass"]
        print(
            "Matched all inputs and verdicts. Solver paths and iteration counts can differ."
        )
    else:
        store(PUBLIC / "pilot.json", out)
        store(PUBLIC / "pilot-cost.json", stamp)
    print("Costs", stamp)
    guard()
    if not passed:
        raise SystemExit(2)


def main():
    if not __debug__:
        raise SystemExit("use assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--lock", action="store_true")
    group.add_argument("--run", action="store_true")
    group.add_argument("--check", action="store_true")
    args = cli.parse_args()
    if args.lock:
        guard()
        lock = dict(stamp=now(), files=fingerprint())
        store(PUBLIC / "protocol.json", lock)
        print("Locked", ex.digest(lock))
    else:
        if args.cache is None:
            cli.error("--cache required")
        if args.run and (PUBLIC / "pilot.json").exists():
            cli.error("already scored, use --check")
        run(args.cache.resolve(), args.check)


if __name__ == "__main__":
    main()
