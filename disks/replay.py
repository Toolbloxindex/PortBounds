"""Independent exact checker for the feedback-disk problem.

No NumPy, optimizer, trigonometric calculation or trusted convergence flag.
The public example records use decimal coefficients. Private replays can also
specify exact binary64 rationals. A certificate binds a numerical instance
but is not a claim about the calibration, impedance convention or data source.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**14
LIMIT = F(1, 10)
VERSION = "portbounds.disk.v1"
POINTS = ("clear", "short")
LABELS = (*POINTS, "both", "open", "empty")
NAMES = ("S11", "S12", "S21", "S22")


class Invalid(ValueError):
    """Malformed proof, false inequality or disagreement with the instance."""


def need(test, reason):
    if not test:
        raise Invalid(reason)


def number(x):
    # All serialized scalars are rationals. Strings may be decimal or a/b.
    if type(x) is int and x.bit_length() <= 4096:
        return F(x)
    need(type(x) is str and 0 < len(x) <= 256, "invalid rational")
    need(set(x) <= set("0123456789-+./eE"), "invalid characters")
    if "e" in x.lower():
        exp = int(x.lower().split("e", 1)[1])
        need(-512 <= exp <= 512, "exponent out of range")
    y = F(x)
    need(
        y.numerator.bit_length() <= 4096 and y.denominator.bit_length() <= 4096,
        "out of range",
    )
    return y


def digest(obj):
    s = json.dumps(
        obj, separators=(",", ":"), ensure_ascii=True, sort_keys=True, allow_nan=False
    )
    return hashlib.sha256(s.encode("ascii")).hexdigest()


@dataclass(frozen=True, slots=True)
class Z:
    r: F
    i: F = F(0)

    def __add__(self, x):
        return Z(self.r + x.r, self.i + x.i)

    def __neg__(self):
        return Z(-self.r, -self.i)

    def __sub__(self, x):
        return Z(self.r - x.r, self.i - x.i)

    def __mul__(self, x):
        return Z(self.r * x.r - self.i * x.i, self.i * x.r + self.r * x.i)

    def scale(self, c):
        return Z(self.r * c, self.i * c)

    def bar(self):
        return Z(self.r, -self.i)

    def sq(self):
        return self.r * self.r + self.i * self.i


ZERO, ONE = Z(F(0)), Z(F(1))
I = (ONE, ZERO, ZERO, ONE)
BASIS = (((0, 0),), ((0, 1), (1, 0)), ((1, 1),))


def parsez(x):
    need(type(x) is list and len(x) == 2, "expected [real, imaginary]")
    return Z(number(x[0]), number(x[1]))


@dataclass(frozen=True)
class Instance:
    S: tuple
    delta: F
    g: Z
    tau2: F

    @classmethod
    def from_record(cls, obj):
        need(
            type(obj) is dict and set(obj) == {"S", "delta", "g", "tau2"},
            "bad instance keys",
        )
        need(type(obj["S"]) is list and len(obj["S"]) == 4, "expected four entries")
        s = tuple(map(parsez, obj["S"]))
        d, g, t = number(obj["delta"]), parsez(obj["g"]), number(obj["tau2"])
        need(
            g.sq() < 1 and d >= 0 and 0 < t < 1,
            "invalid load, radius or reflection mask",
        )
        return cls(s, d, g, t)

    def convex(self):
        return (ONE - self.g * self.S[3]).sq() >= self.delta**2 * self.g.sq()


def adj(m):
    return tuple(m[k].bar() for k in (0, 2, 1, 3))


def product(a, b):
    return (
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    )


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def scale(a, t):
    return tuple(x.scale(t) for x in a)


def psd(m, strict=False):
    a, b, c, d = m
    if a.i or d.i or b != c.bar():
        return False
    det = a.r * d.r - b.sq()
    return (
        (a.r > 0 and d.r > 0 and det > 0)
        if strict
        else (a.r >= 0 and d.r >= 0 and det >= 0)
    )


def below(m, t, strict=True):
    return psd(minus(scale(I, t * t), product(adj(m), m)), strict)


def reflection(x, g):
    a, b, c, d = x
    denom = ONE - g * d
    need(denom.sq() > 0, "load pole")
    return (a - g * (a * d - b * c)).sq() / denom.sq()


def ints(v, n):
    need(
        type(v) is list
        and len(v) == n
        and all(type(x) is int and x.bit_length() <= 192 for x in v),
        "bad signed integer vector",
    )


def matrix(v):
    ints(v, 6)
    a, b, d = (Z(F(v[i], UNIT), F(v[i + 1], UNIT)) for i in (0, 2, 4))
    return (a, b, b, d)


def witness(instance, v):
    x = matrix(v)
    need(below(x, F(1)), "witness not strictly contractive")
    need(
        below(minus(x, instance.S), instance.delta),
        "witness outside strict error budget",
    )
    test = reflection(x, instance.g)
    need(test != instance.tau2, "witness on threshold")
    return "clear" if test < instance.tau2 else "short"


def quadratics(instance):
    """Return pairs of (quadratic, cross and constant) coefficient matrices."""
    need(instance.convex(), "negative feedback Schur complement")
    g, s = instance.g, instance.S
    G = (ZERO, ZERO, ZERO, g)
    q = product(adj(G), G)
    free = minus(I, q), scale(adj(G), -1), scale(I, -1)
    n = minus(I, product(s, G))
    e = instance.delta**2
    error = (
        minus(product(adj(n), n), scale(q, e)),
        minus(scale(product(adj(n), s), -1), scale(adj(G), e)),
        minus(product(adj(s), s), scale(I, e)),
    )
    need(psd(free[0], True) and psd(error[0]), "invalid quadratic matrices")
    return free, error


def weight(v):
    a, b, c, d = (F(x) for x in v)
    w = (Z(a), Z(b, c), Z(b, -c), Z(d))
    need(psd(w), "nonpositive matrix weight")
    return w


def weighted_block(qrp, data):
    """Evaluate the coefficients directly using sparse symmetric basis vectors.

    H_ij = tr(W E_i^* Q E_j). The last homogeneous index represents 1.
    The off-diagonal matrix entry ordering is 12 then 21, without conjugation
    on the unknown symmetric matrix.
    """
    ints(data, 8)
    need(any(data), "all weights vanish")
    h = [[ZERO for _ in range(4)] for _ in range(4)]
    for p, (q, r, c) in enumerate(qrp):
        w = weight(data[4 * p : 4 * p + 4])
        rw = product(r, w)
        cw = product(c, w)
        h[3][3] += cw[0] + cw[3]
        for j, Ej in enumerate(BASIS):
            h[j][3] += sum((rw[2 * a + b] for a, b in Ej), ZERO)
            for k, Ek in enumerate(BASIS):
                h[j][k] += sum(
                    (q[2 * a + x] * w[2 * y + b] for a, b in Ej for x, y in Ek), ZERO
                )
    for j in range(3):
        h[3][j] = h[j][3].bar()
    need(
        all(h[j][k] == h[k][j].bar() for j in range(4) for k in range(4)),
        "weighted form not Hermitian",
    )
    return h


def disk(qrp, weights):
    """Minimize over Y22 then Y12. Singular pivots must have a null row."""
    h = weighted_block(qrp, weights)
    for pivot in (2, 1):
        a = h[pivot][pivot]
        need(a.i == 0 and a.r >= 0, "invalid pivot")
        live = tuple(i for i in range(4) if i < pivot or i == 3)
        if a.r == 0:
            need(
                all(h[pivot][i] == ZERO for i in live), "unbounded eliminated direction"
            )
            continue
        for i in live:
            for j in live:
                h[i][j] -= (h[i][pivot] * h[pivot][j]).scale(1 / a.r)
    a, b, c = h[0][0], h[0][3], h[3][3]
    need(a.i == c.i == 0 and a.r >= 0, "invalid disk")
    return a.r, b, c.r


def on_boundary(disk, t):
    """At |y|²=t the disk cuts out a half-plane Ax+By<=C."""
    a, b, c = disk
    return (2 * b.r, 2 * b.i, -c - a * t)


def excluded(disks, t):
    """Test whether all rational half-planes together avoid the circle.

    Finite if the intersection is a polygon. Strips, rays, lines, empty
    sets, constant inequalities and tangency are also handled exactly.
    """
    need(len(disks) <= 64, "too many disk weights")
    lines = []
    for d in disks:
        a, b, c = on_boundary(d, t)
        if a == b == 0:
            if c < 0:
                return True
            continue
        if c < 0 and c * c > t * (a * a + b * b):
            return True
        lines.append((a, b, c))
    if not lines:
        return False

    def inside(x, y):
        return all(a * x + b * y <= c for a, b, c in lines)

    def infinite(x, y):
        return all(a * x + b * y <= 0 for a, b, c in lines)

    radii = []
    if inside(F(0), F(0)):
        radii.append(F(0))
    unbounded = False
    for i, (a, b, c) in enumerate(lines):
        length = a * a + b * b
        if infinite(b, -a) or infinite(-b, a):
            unbounded = True
        if inside(a * c / length, b * c / length):
            radii.append(c * c / length)
        for d, e, f in lines[:i]:
            det = a * e - b * d
            if det:
                x, y = (c * e - b * f) / det, (a * f - c * d) / det
                if inside(x, y):
                    radii.append(x * x + y * y)
    # Minimum at the origin, a line foot or a vertex. A bounded nonempty
    # intersection has a farthest vertex. Equality must never be excluded.
    return not radii or min(radii) > t or (not unbounded and max(radii) < t)


def reciprocal_disk(instance):
    """Exact symmetry-only bound from averaging two residual Gram matrices."""
    a, b, c, d = instance.S
    v = (b + c).scale(F(1, 2))
    t = (b - c).scale(F(1, 2)).sq()
    r = instance.delta**2 - t
    g = instance.g
    u = ONE - g * d
    h = u.sq() - g.sq() * r
    need(h > 0 and r >= 0, "reciprocal disk not regular")
    center = a + (g * v * v * u.bar()).scale(1 / h)
    radius2 = r * (1 + (g * v).sq() / h) ** 2
    return F(1), -center, center.sq() - radius2


def cut(instance, qrp, w):
    if w == "reciprocal":
        return reciprocal_disk(instance)
    return disk(qrp, w)


def closed_evidence(s):
    """Simple necessary conditions for even one contraction to exist."""
    a, b, c, d = s.S
    return not below(s.S, F(1) + s.delta, False) or (b - c).sq() > 4 * s.delta * s.delta


def empty_cut(s, pairs):
    """Positive completed quadratic excludes every y and every model."""
    q = quadratics(s)
    need(type(pairs) is list and len(pairs) == 1, "one infeasibility cut required")
    a, b, c = disk(q, pairs[0])
    return c > 0 and ((a == 0 and b == ZERO) or (a > 0 and a * c > b.sq()))


def check(record, proof):
    """Return the proved label, with 'open' reserved for a missing proof."""
    s = Instance.from_record(record)
    need(
        type(proof) is dict and set(proof) == {"v", "bind", "label", "points", "cuts"},
        "bad proof keys",
    )
    need(
        proof["v"] == VERSION and proof["bind"] == digest(record),
        "wrong input or version",
    )
    label, points, cuts = proof["label"], proof["points"], proof["cuts"]
    need(
        label in LABELS and type(points) is list and type(cuts) is list,
        "bad label or evidence",
    )
    if label == "open":
        need(not points and not cuts, "unexpected open evidence")
    elif label == "empty":
        need(not points, "infeasible instance cannot have a point")
        need(
            (not cuts and closed_evidence(s)) or (cuts and empty_cut(s, cuts)),
            "no exclusion",
        )
    elif label == "both":
        need(
            len(points) == 2
            and not cuts
            and [witness(s, v) for v in points] == list(POINTS),
            "bad pair",
        )
    else:
        need(
            len(points) == 1
            and witness(s, points[0]) == label
            and 1 <= len(cuts) <= 64,
            "no anchor or cut",
        )
        qrp = quadratics(s)
        disks = [cut(s, qrp, c) for c in cuts]
        need(excluded(disks, s.tau2), "threshold not separated")
    return label


def package(record, label, points, cuts):
    return dict(v=VERSION, bind=digest(record), label=label, points=points, cuts=cuts)


def load_json(p):
    def nodups(items):
        result = {}
        for k, v in items:
            need(k not in result, "duplicate JSON key")
            result[k] = v
        return result

    need(
        p.is_file() and p.stat().st_size <= 64 * 1024**2, "missing or excessive replay"
    )
    return json.loads(p.read_bytes(), object_pairs_hook=nodups)


def audit_list(rows, second=True):
    """Check all public or private certificates, including unresolved counts."""
    from collections import Counter

    if second:
        from second import audit
    keys = set()
    counts = Counter()
    num_arcs = 0
    for row in rows:
        rec, proof = row["input"], row["proof"]
        name = row["id"]
        need(type(name) is str and name and name not in keys, "duplicate or invalid id")
        keys.add(name)
        verdict = check(rec, proof)
        if second:
            num_arcs += audit(rec, proof)
        counts[verdict] += 1
        if row.get("expect") is not None:
            need(verdict == row["expect"], "mismatched known control")
        if "local" in row and row["local"] is not None:
            need(
                check(rec, row["local"]) == "both" and verdict in ("both", "open"),
                "local conflict",
            )
            if second:
                audit(rec, row["local"])
    return dict(total=len(keys), counts=dict(counts), dyadic_intervals=num_arcs)


def run():
    from argparse import ArgumentParser

    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--file",
        type=Path,
        help="Verify one local JSON file containing an input and a proof, or a list of records.",
    )
    p.add_argument(
        "--require-private",
        action="store_true",
        help="Require local, regenerated pilot certificates.",
    )
    args = p.parse_args()
    if args.file is not None:
        obj = load_json(args.file)
        if isinstance(obj, dict):
            status = check(obj["input"], obj["proof"])
            print(status)
            if number(obj["input"]["tau2"]) == LIMIT:
                from second import audit

                print("Independent arc checks", audit(obj["input"], obj["proof"]))
        else:
            print(audit_list(obj))
        return
    rows = load_json(HERE / "receipts/examples.json")
    need(len(rows) >= 9, "missing examples")
    print("Bundled examples", audit_list(rows))
    table = load_json(HERE / "receipts/pilot.json")
    need(
        len(table["rows"]) == 213 and len(set(k["id"] for k in table["rows"])) == 213,
        "target coverage",
    )
    need(len(table["controls"]) >= 100, "control coverage")
    from collections import Counter

    sig = Counter(k["label"] for k in table["rows"])
    need(dict(sig) == table["summary"]["counts"], "label totals")
    print("Pilot receipt", dict(sig))
    work = HERE / "cache/pilot_proofs.json"
    if work.is_file():
        source = load_json(work)
        for group in ("rows", "controls"):
            for a, b in zip(source[group], table[group], strict=True):
                need(
                    a["id"] == b["id"] and a["proof"]["label"] == b["label"],
                    "record mismatch",
                )
                need(
                    a["proof"]["bind"] == b["input_sha256"],
                    "cohort input hash mismatch",
                )
            print(group, audit_list(source[group]))
    else:
        need(
            not args.require_private,
            "regenerate the manufacturer pilot before this check",
        )
        print(
            "No manufacturer input replay. Only bundled public examples and aggregate counts checked."
        )
        print(
            "Use pilot.py --cache PATH --check then replay.py --require-private for that part."
        )


if __name__ == "__main__":
    run()
