"""Evaluate the frozen independent cohort, writing no public measured arrays."""

from pathlib import Path
import collections
import platform
import argparse
import time, os, json

for key in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[key] = "1"

import pilot
import replay as ex
import second
import sdp
import cohort as c
import transfer_files as table
import transfer_screen as screen

ROOT = table.HERE.parent
P = table.HERE / "transfer"
PRIVATE = table.HERE / "cache/replication"
PLAN = ROOT / "plans/port-transfer/plan.lock.json"
MAN = P / "manifest.json"


def save(p, v):
    pilot.store(p, v, exclusive=True)


def files():
    r = pilot.fingerprint()
    more = [P / "inputs.csv", table.HERE / "TRANSFER.md"] + [
        table.HERE / q
        for q in [
            "sdp.py",
            "probe.py",
            "near.py",
            "margin.py",
            "touchstone.py",
            "transfer.py",
            "transfer_files.py",
            "transfer_screen.py",
            "transfer_audit.py",
            "transfer_tests.py",
        ]
    ]
    return {
        **r,
        **{p.relative_to(ROOT).as_posix(): c.sha(p.read_bytes()) for p in more},
    }


def verify():
    if not __debug__:
        raise SystemExit("enable assertions")
    lock = ex.load_json(PLAN)["snapshot"]
    assert (
        c.sha(MAN.read_bytes()) in lock["command"]
        and lock["parent_run"] == "reciprocal-disks"
        and lock["stage"] == "confirmation"
    )
    assert files() == ex.load_json(MAN)
    print("Transfer source digests and decision record match")


def guard():
    pilot.guard()
    if pilot.usage()["wall"] > 7200:
        raise RuntimeError("two-hour pause")


def evaluate(case, primary, meters):
    pub, study, cost = pilot.compare(case, primary)
    rec = case["input"]
    for k, v in cost.items():
        meters[k] += v[0]
    pub.update({k: case[k] for k in ("file", "group", "subgroup", "adjacent")})
    pub["proof"] = ex.digest(study["proof"])
    pub["valid"] = bool(
        pub["native"] and pub["roundoff"] and pub["label"] in ("clear", "short", "both")
    )
    pub["new_stable"] = bool(
        primary
        and pub["valid"]
        and pub["label"] in ex.POINTS
        and not pub["prior"]["final"]
        and pub["lip"] not in ex.POINTS
    )
    if primary:
        then = time.process_time()
        try:
            q, info = sdp.solve(rec)
            v = ex.check(rec, q)
            second.audit(rec, q)
            if v != "open" and (
                (pub["label"] != "open" and v != pub["label"])
                or (pub["local"] and v != "both")
            ):
                pub["conflict"] = True
            pub.update(conic=v, status=[str(s[0]) for s in info])
            study["conic"] = q
        except Exception as e:
            pub.update(conic="error", conic_error=type(e).__name__)
        finally:
            meters["conic"] += time.process_time() - then
    study["native"] = case["native"]
    return pub, study


def counts(y):
    qualified = [r for r in y if r["valid"]]
    a = [r for r in qualified if r["new_stable"]]
    return dict(
        n=len(y),
        files=len({r["file"] for r in y}),
        families=len({r["family"] for r in y}),
        resolved=len(qualified),
        decisions=dict(collections.Counter(r["label"] for r in qualified)),
        additional=len(a),
        additional_files=len({r["file"] for r in a}),
        additional_families=len({r["family"] for r in a}),
        sampled_extensions=sum(r["label"] in r["adjacent"] for r in a),
        prior_scalar=sum(bool(r["prior"] and r["prior"]["final"]) for r in y),
        prior_two=sum(r["lip"] in ex.POINTS for r in y),
        direct_pairs=sum(r["local"] for r in y),
        errors=sum(bool(r["error"]) for r in y),
        conflicts=sum(r["conflict"] for r in y),
        conic=dict(collections.Counter(r["conic"] for r in y if "conic" in r)),
        intervals=sum(r["dyadic_intervals"] for r in qualified),
    )


def grade(out):
    files = out["design"]["files"]
    x = out["hard"]
    u = out["controls"]
    a = counts(x)
    b = counts(u)
    eligible = sum(not r["status"].startswith("duplicate_") for r in files)
    scanned = sum(r["status"] == "used" for r in files)
    effective = a["n"] + out["design"]["near"]
    additional = {r["file"] for r in x if r["group"] != "avx" and r["new_stable"]}
    cohorts = {
        f: counts([v for v in x if v["group"] == f]) for f in ("avx", "lab", "clay")
    }
    families = {
        f: counts([v for v in x if v["family"] == f])
        for f in ("avx0", "avx1", "avx2", "avx3", "avx4", "switch", "clay")
    }
    parts = {
        f: counts([v for v in x if v["subgroup"] == f])
        for f in ("reference", "device1", "device2")
    }
    guards = (
        len(files) == 131
        and scanned * 100 >= eligible * 95
        and b["resolved"] == b["n"] >= 100
        and a["conflicts"] == b["conflicts"] == a["errors"] == b["errors"] == 0
        and all(r["label"] == r["expect"] for r in u)
    )
    enough = a["n"] >= 60 and a["files"] >= 12 and a["families"] >= 2
    effect = (
        a["resolved"] * 10 >= 9 * effective
        and a["additional"] >= 20
        and a["additional_files"] >= 5
        and a["additional_families"] >= 2
    )
    ok = "INCONCLUSIVE" if not enough else ("GO" if guards and effect else "STOP")
    return dict(
        challenge=a,
        controls=b,
        collections=cohorts,
        families=families,
        laboratory=parts,
        eligible=eligible,
        scanned=scanned,
        evaluated=out["design"]["denominator"],
        guard_pass=guards,
        verdict=ok,
        laboratory_extension=bool(
            ok == "GO"
            and cohorts["lab"]["additional"]
            and cohorts["clay"]["additional"]
            and len(additional) >= 3
        ),
        laboratory_files=len(additional),
    )


def run(root, check):
    guard()
    started = pilot.now()
    (sets, meta), basecost = pilot.safe_time(lambda: screen.make(root, guard))
    print(
        "Decisions",
        meta["denominator"],
        "challenges",
        len(sets["hard"]),
        "controls",
        len(sets["controls"]),
        flush=True,
    )
    meters = collections.Counter()
    pub = dict(
        design=meta, lock=c.sha(PLAN.read_bytes()), manifest=c.sha(MAN.read_bytes())
    )
    PRIVATE.mkdir(exist_ok=True, parents=True)
    tmp = PRIVATE / "trial.partial"
    with tmp.open("w", encoding="utf-8", newline="\n") as log:
        for section in ("hard", "controls"):
            pub[section] = []
            for j, case in enumerate(sets[section]):
                guard()
                report, rec = evaluate(case, section == "hard", meters)
                pub[section].append(report)
                log.write(json.dumps(rec, sort_keys=True, allow_nan=False) + "\n")
                if j % 50 == 0:
                    log.flush()
                    print(
                        section, j + 1, "cpu", round(time.process_time(), 2), flush=True
                    )
    guard()
    tmp.replace(PRIVATE / "proofs.jsonl")
    pub["summary"] = grade(pub)
    cost = dict(
        started=started,
        ended=pilot.now(),
        python=platform.python_version(),
        numpy=pilot.np.__version__,
        scipy=pilot.scipy.__version__,
        clarabel=sdp.cl.__version__,
        prior_cpu=basecost[0],
        parts_cpu=meters,
        **pilot.usage(),
    )
    print(
        json.dumps(pub["summary"]["challenge"]),
        pub["summary"]["verdict"],
        "external",
        pub["summary"]["laboratory_extension"],
    )
    print(cost)
    if check:
        old = ex.load_json(P / "results.json")
        assert old == pub, "detailed run changed, inspect per-case replay"
        print("Entire record agrees")
    else:
        save(P / "results.json", pub)
        save(P / "cost.json", cost)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "action", choices=("freeze", "integrity", "fetch", "record", "check")
    )
    ap.add_argument("--cache", type=Path, default=table.HERE / "cache/inputs")
    a = ap.parse_args()
    if a.action == "freeze":
        save(MAN, files())
        print(c.sha(MAN.read_bytes()))
    else:
        verify()
        if a.action == "fetch":
            table.fetch(a.cache)
        if a.action in ("record", "check"):
            run(a.cache, a.action == "check")
