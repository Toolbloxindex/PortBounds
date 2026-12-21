"""Build companion backward-error certificates using the fixed-radius engine.

This is a separate constructive demonstration. The pilot has fixed budgets.
"""

import os

for v in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[v] = "1"

from collections import Counter
import math
import argparse
import time
from fractions import Fraction as F
import json

import numpy as np
import replay as ex
import solver
import near


GRID = 10**12


def normal(S, X, dist, kind):
    """Propose a dual matrix. The exact test in near.py is unconditional."""
    a, b, c, d = S.ravel()
    t = abs(b - c) / 2
    phase = (b - c) / (2 * t) if t else 1.0
    J = np.array([[0, 1], [-1, 0]], complex)
    if kind == 1:
        return phase * J * 0.5
    if kind == 2:
        u, s, v = np.linalg.svd((S + S.T) * 0.5)
        D = np.outer(u[:, 0], v[0])
        return ((s[0] - 1) * (D + D.T) / 2 + t * phase * J / 2) / dist
    if kind == 4:
        u, s, v = np.linalg.svd(S)
        return np.outer(u[:, 0], v[0])
    # Differentiate d² = ||p||²+t²+1-||r||²-2|h|sqrt(1-||r||²).
    z = (
        np.array([(a + d) * 0.5, (a - d) * (-0.5j), (b + c) * (-0.5j)])
        * phase.conjugate()
    )
    p, r = z.real, z.imag
    R = np.linalg.norm(r)
    e = r / R
    h = p @ e
    v = math.sqrt(max(0.0, 1 - R * R))
    if v < 1e-13 or t < 1e-14:
        u, _, w = np.linalg.svd(S - X)
        return np.outer(u[:, 0], w[0])
    k = np.sign(h)
    gp = (p - k * v * e) / dist
    gr = ((abs(h) / v - 1) * r - k * v / R * (p - h * e)) / dist
    gs = phase * complex(t / dist, (gp @ r - gr @ p) / t)
    a, b, c = phase * (gp + 1j * gr)
    return np.array([[a + 1j * b, 1j * c + gs], [1j * c - gs, a - 1j * b]]) / 2


def quantize(x):
    return [int(round(float(t) * 10**15)) for z in x.ravel() for t in (z.real, z.imag)]


def floor_ratio(f):
    return f.numerator // f.denominator


def first(context):
    base = dict(context, delta="1")
    inp = ex.Instance.from_record(base)
    S, _, g, tau = solver.arr(inp)
    X, d, k = solver.rp.nearest(S)
    d, k = float(d), int(k)
    a, Y = 0, []
    if d > 1.0e-12:
        W = normal(S, X, d, k)
        # Any candidate can serve as long as it separates.
        if np.isfinite(W).all() and np.max(np.abs(W)) > 0:
            Y = quantize(W)
            a = max(0, floor_ratio(near.dual(base, Y) * GRID) - 1)
        if a == 0:
            Y = []
    for gap in (5, 20, 100, 1000, 10000):
        hi = F(math.ceil(d * GRID) + gap, GRID)
        for frac in (0.25, 0.60, 0.83):
            p = solver.pack(X * (1 - frac * gap / GRID))
            try:
                lab = ex.witness(
                    ex.Instance.from_record(dict(context, delta=str(hi))), p
                )
            except ex.Invalid:
                continue
            entry = dict(lo=str(F(a, GRID)), hi=str(hi), normal=Y, point=p, side=lab)
            near.feasibility(context, entry)
            return entry, k
    raise ArithmeticError("could not strictly verify an admission point")


def upper_point_radius(context, v):
    """A rigorous upper bound on the error norm at an encoded witness."""
    s = ex.Instance.from_record(dict(context, delta="1"))
    x = ex.minus(ex.matrix(v), s.S)
    h = sum(z.sq() for z in x)
    a, b, c, d = x
    p = (a * d - b * c).sq()
    return near.root_upper((h + near.root_upper(h * h - 4 * p)) / 2)


def solve(context, accuracy=F(1, 10**8), max_calls=54, guard=lambda: None):
    """Enclose the onset of ambiguity. No unverified optimization decides a side."""
    f, kind = first(context)
    lo, hi = near.feasibility(context, f)
    l, h = lo, None
    stable, pair = None, None
    calls = []

    def query(d, stages=10):
        nonlocal l, h, stable, pair
        guard()
        rec = dict(context, delta=str(d))
        p, work = solver.solve(rec, stages=stages)
        calls.append((str(d), p["label"], work["steps"], work["cuts"]))
        if p["label"] == "both":
            # A returned pair often has more room than was requested.
            u = max(upper_point_radius(context, v) for v in p["points"])
            tight = max(hi, F(floor_ratio(u * GRID) + 2, GRID))
            d = min(d, tight) if d >= hi else d
            if (h is None or d < h) and d >= hi:
                h = d
                target = dict(context, delta=str(h))
                pair = dict(p, bind=ex.digest(target))
                ex.check(target, pair)
        elif p["label"] in ex.POINTS:
            if p["label"] != f["side"] and d >= hi:
                raise RuntimeError("opposite stable result at known admissible point")
            if d >= hi and d > l:
                l = d
                stable = p
        if h is not None and h <= l:
            raise RuntimeError("overlapping certificate error")
        return p["label"]

    for inc in (F(1, 100), F(1, 25), F(1, 10), F(1, 4), F(1, 2), F(1), F(3, 2)):
        if h is not None:
            break
        query(max(inc, hi + inc))
    if h is None:
        raise ArithmeticError("no crossing within search radius")
    unknown = 0
    while h - l > accuracy and len(calls) < max_calls:
        d = F(floor_ratio((h + l) * GRID / 2), GRID)
        if d <= l or d >= h:
            break
        last = (l, h)
        query(d, 11)
        if last == (l, h):
            unknown += 1
            query(d, 13)
            if last == (l, h):
                for v in (F(1, 3), F(2, 3)):
                    trial = F(
                        floor_ratio((last[0] * (1 - v) + last[1] * v) * GRID), GRID
                    )
                    if l < trial < h:
                        query(trial, 13)
            if last == (l, h):
                break
    entry = dict(
        v=near.VERSION,
        context=context,
        first=f,
        change=dict(lo=str(l), hi=str(h), stable=stable, pair=pair),
    )
    a, b, l, h = near.bracket(entry)
    log = dict(
        algorithm="feedback and bisection",
        branch=kind,
        calls=calls,
        bounds=[str(x) for x in (a, b, l, h)],
        width=float(h - l),
        unknown_rounds=unknown,
    )
    return entry, log


def jobs():
    examples = ex.load_json(solver.HERE.parent / "Reciprocal/certificates.json")
    for j, item in enumerate(examples["cases"]):
        raw = item["rows"][-1]["row"]
        entries = [raw[k : k + 2] for k in (1, 5, 3, 7)]
        for Z in (25, 50, 100):
            yield (
                f"through-{j + 1}-{Z}",
                dict(S=entries, g=[str(F(Z - 50, Z + 50)), 0], tau2="1/10"),
            )


def main():
    if not __debug__:
        raise SystemExit("use assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    clock = time.process_time()
    entries, logs = {}, {}
    p = solver.HERE / "receipts/margins.json"
    if args.check:
        known = ex.load_json(p)
    for name, c in jobs():
        if (solver.HERE.parent / "PAUSE").exists():
            raise SystemExit("protected timing window")
        entry, log = solve(c)
        entries[name] = entry
        logs[name] = log
        a, b, l, h = near.bracket(entry)
        print(
            name,
            len(log["calls"]),
            [float(x) for x in (a, b, l, h)],
            log["branch"],
            log["width"],
            flush=True,
        )
        if args.check:
            A, B, L, H = near.bracket(known[name])
            assert known[name]["context"] == c
            assert max(a, A) <= min(b, B) and max(l, L) <= min(h, H)
        if log["width"] > 1.0e-6:
            print("Wide interval, retained")
    if not args.check:
        for path, body in [(p, entries), (p.with_name("margin-search.json"), logs)]:
            with path.open("x", encoding="utf-8", newline="\n") as f:
                json.dump(body, f, indent=2, sort_keys=True)
                f.write("\n")
    print("Margin CPU", time.process_time() - clock)


if __name__ == "__main__":
    main()
