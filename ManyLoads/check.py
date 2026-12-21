"""Generate and validate 128 rational multi-load cases without floating point."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from random import Random

from construction import (
    ZERO,
    P,
    S,
    build,
    cap2,
    damp,
    inequalities,
    multiply,
    patches,
    plus,
    positive_axis,
    size,
    validate_nodes,
)

BASE = Path(__file__).resolve().parent
REPORT = BASE / "results.json"
SETUP = (Q(-1, 2), Q(0), Q(1, 3))
N = 128


def create(j):
    """Output at DC and one, two or three positive frequencies, with real symmetry."""
    g = Random(53841 + j)
    freqs = [Q(f, g.choice((1, 2, 3))) for f in g.sample([1, 5, 7, 11, 13], 1 + j % 3)]

    def phase(f):
        u = (
            (Q(1), Q(0))
            if f == 0
            else g.choice(
                [(Q(3, 5), Q(4, 5)), (Q(0), Q(1)), (Q(5, 13), Q(-12, 13)), (Q(1), 0)]
            )
        )
        return multiply(u, g.choice((-1, 1)))

    data = {}
    for i, f in enumerate(([Q(0)] if j % 2 == 0 else []) + freqs):
        if i == 0 and j % 4 in (0, 1):
            data[f] = (multiply(phase(f), Q(1, 8)), ZERO, phase(f))
        else:
            c, s = g.choice(
                [(Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5)), (Q(5, 13), Q(12, 13))]
            )
            d1 = multiply(phase(f), Q(1) if i % 2 else Q(3, 4))
            d2 = multiply(phase(f), g.choice([Q(1, 8), Q(1, 3), Q(1, 2)]))
            a = plus(multiply(d1, c * c), multiply(d2, s * s))
            b = multiply(plus(d1, multiply(d2, -1)), c * s)
            z = plus(multiply(d1, s * s), multiply(d2, c * c))
            data[f] = (a, b, z)
    return data


def maps():
    for k in range(1, 31):
        a = P([(-1) ** i * (i + 3) ** 2 for i in range(k + 1)])
        u, v = patches(a)
        for t in (0, 1, 2, 3, 7):
            assert u.at(t) == (2 + t) ** k * a.at(Q(t, t + 2))
            assert v.at(t) == a.at(1 + 2 * t)
    p = (S - 3) * (S - 3) * (S + 4)
    assert positive_axis(p + 1, [])[0] and not positive_axis(p - 1, [])[0]
    assert positive_axis((S - 4) * (S - 4), [2])[0] and not positive_axis(S - 4, [2])[0]
    for k in range(3, 90, 7):
        h = Q(1, k)
        cap = 1 - h / 2
        left = -(cap - 1) / h
        right = (cap - 1) / h
        assert left == Q(1, 2) and right == -Q(1, 2) and left > right


def solve(j, details=False):
    data = create(j)
    caps = {g: max(cap2(x, g) for x in data.values()) for g in SETUP}
    assert all(0 < u <= 1 for u in caps.values())
    parts = build(data)
    M, K = parts[:2]
    attempts = []
    for d in (0, M * 8, M * 32, M * 128, M * 512, M * 2048):
        model = damp(parts, d)
        validate_nodes(model, data)
        report = {
            name: positive_axis(p, list(data)) for name, p in inequalities(model, caps)
        }
        attempts.append(
            [d, [name for name, (ok, depth, count) in report.items() if not ok]]
        )
        if d and all(ok for ok, _, _ in report.values()):
            h = hashlib.sha256(
                json.dumps(model, separators=(",", ":")).encode()
            ).hexdigest()
            largest = max(u[1] for u in report.values())
            leaves = sum(u[2] for u in report.values())
            out = {
                "id": j,
                "nodes": [str(f) for f in sorted(data)],
                "degree": len(model[-1]) - 1,
                "M": M,
                "K": K,
                "d": d,
                "squared_caps": {str(g): str(t) for g, t in caps.items()},
                "lossless_internal": any(size(x[2]) == 1 for x in data.values()),
                "max_depth": largest,
                "patches": leaves,
                "coefficients_sha256": h,
                "trials": attempts,
            }
            if details:
                out["polynomials_a_b_c_h"] = [list(row) for row in model]
            return out
    raise AssertionError((j, attempts))


def main():
    if not __debug__:
        raise SystemExit("use assertions")
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--record", action="store_true")
    mode.add_argument("--case", type=int, choices=range(N))
    a = p.parse_args()
    maps()
    if a.case is not None:
        print(json.dumps(solve(a.case, True), indent=2))
        return
    cases = []
    for i in range(N):
        cases.append(solve(i))
        if i % 16 == 15:
            print(i + 1, "polynomial profiles", flush=True)
    controls = sum(bool(x["trials"][0][1]) for x in cases)
    assert controls > 0
    summary = {
        "cases": len(cases),
        "internal": sum(x["lossless_internal"] for x in cases),
        "zero_damping_rejections": controls,
        "patches": sum(x["patches"] for x in cases),
        "maximum_degree": max(x["degree"] for x in cases),
        "max_depth": max(x["max_depth"] for x in cases),
    }
    raw = (
        json.dumps({"summary": summary, "rows": cases}, indent=2, sort_keys=True) + "\n"
    ).encode()
    if a.record:
        with REPORT.open("xb") as f:
            f.write(raw)
    if a.check:
        assert raw == REPORT.read_bytes()
    print("PASS", summary)


if __name__ == "__main__":
    main()
