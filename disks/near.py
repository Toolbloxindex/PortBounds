"""A posteriori certificate for the least error allowing a symmetric contraction.

The separating normal verifies a lower bound independently of how it was
computed. All square roots used for the proof are rounded upwards with
integer arithmetic. All submitted numerical data are strictly rational.
"""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
import sys

import replay as ex


VERSION = "portbounds.margin.v1"
PRECISION = 10**36


def root_upper(a):
    ex.need(a >= 0, "negative radical")
    k = isqrt(a.numerator * PRECISION * PRECISION // a.denominator)
    u = F(k, PRECISION)
    if u * u < a:
        u += F(1, PRECISION)
    ex.need(u * u >= a, "bad square root bound")
    return u


def trace_upper(X):
    a, b, c, d = X
    return root_upper(sum(z.sq() for z in X) + 2 * root_upper((a * d - b * c).sq()))


def dual(record, v):
    """The denominator ||Y||_* pairs with spectral error.

    For a symmetric X the numerator subtracts a rigorous upper bound on
    <Y,X>, namely the nuclear norm of (Y+Y^T)/2. No strong duality or
    subgradient code is needed to verify the separation inequality.
    """
    s = ex.Instance.from_record(record)
    ex.ints(v, 8)
    ex.need(any(v), "zero normal")
    y = [ex.Z(F(v[i]), F(v[i + 1])) for i in range(0, 8, 2)]
    h = (y[1] + y[2]).scale(F(1, 2))
    t = (y[0], h, h, y[3])
    pairing = sum((u.bar() * x).r for u, x in zip(y, s.S, strict=True))
    denom = trace_upper(y)
    return max(F(0), (pairing - trace_upper(t)) / denom)


def feasibility(context, c):
    ex.need(
        set(context) == {"S", "g", "tau2"}
        and set(c) == {"lo", "hi", "normal", "point", "side"},
        "wrong keys",
    )
    a, b = ex.number(c["lo"]), ex.number(c["hi"])
    ex.need(0 <= a < b, "bad admissibility bracket")
    r = dict(context, delta=c["hi"])
    if a > 0:
        ex.need(dual(r, c["normal"]) > a, "lower bound not established")
    else:
        ex.need(c["normal"] == [], "trivial lower bound must not imply separation")
    side = ex.witness(ex.Instance.from_record(r), c["point"])
    ex.need(side == c["side"], "wrong feasible side")
    if ex.number(context["tau2"]) == ex.LIMIT:
        import second

        ex.need(
            second.point(second.unpack(r), c["point"]) == side, "second point check"
        )
    return a, b


def bracket(entry):
    """Check a load-specific radius for both outcomes.

    A single stable decision at L rules out opposite witnesses for any
    smaller budget. A pair at H remains valid at every larger budget.
    """
    ex.need(
        set(entry) == {"v", "context", "first", "change"} and entry["v"] == VERSION,
        "bad margin type",
    )
    c = entry["context"]
    a, b = feasibility(c, entry["first"])
    z = entry["change"]
    ex.need(set(z) == {"lo", "hi", "stable", "pair"}, "invalid crossing keys")
    l, h = ex.number(z["lo"]), ex.number(z["hi"])
    ex.need(a <= l < h and b <= h, "inconsistent brackets")
    if z["stable"] is None:
        ex.need(l == a, "unproved lower bound")
    else:
        low = dict(c, delta=z["lo"])
        ex.need(
            ex.check(low, z["stable"]) == entry["first"]["side"] and b <= l,
            "inconsistent first side",
        )
        if ex.number(c["tau2"]) == ex.LIMIT:
            import second

            second.audit(low, z["stable"])
    high = dict(c, delta=z["hi"])
    ex.need(ex.check(high, z["pair"]) == "both", "missing disagreement")
    if ex.number(c["tau2"]) == ex.LIMIT:
        import second

        second.audit(high, z["pair"])
    return a, b, l, h


def at(entry, delta):
    d = ex.number(delta)
    ex.need(d >= 0, "negative budget")
    a, b, l, h = bracket(entry)
    if a > 0 and d <= a:
        return "empty"
    if d >= h:
        return "both"
    if b <= d <= l and entry["change"]["stable"] is not None:
        return entry["first"]["side"]
    return "open"


def main(args):
    p = Path(args[0]) if args else Path(__file__).parent / "receipts/margins.json"
    data = ex.load_json(p)
    if "context" in data:
        data = {"selected": data}
    for key, entry in data.items():
        a, b, l, h = bracket(entry)
        print(
            key,
            "admission",
            float(a),
            float(b),
            "switch",
            float(l),
            float(h),
            entry["first"]["side"],
        )
        if len(args) == 2:
            print("  at", args[1], at(entry, args[1]))


if __name__ == "__main__":
    main(sys.argv[1:])
