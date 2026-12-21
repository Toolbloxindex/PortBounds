"""Independent 10 dB certificate audit using only integer polynomial signs.

The primary checker uses rational Hermitian coefficients and an intersection
of half-planes. This file constructs the two original wave maps, reverses
the Schur elimination order, and covers the circle by dyadic rational arcs.
It imports neither the solver nor the primary checker.
"""

from fractions import Fraction
from math import lcm
import hashlib
import json


def must(b):
    if not b:
        raise ValueError("independent integer audit failed")


def plus(u, v):
    return u[0] + v[0], u[1] + v[1]


def minus(u, v):
    return u[0] - v[0], u[1] - v[1]


def conj(u):
    return u[0], -u[1]


def times(u, v):
    return u[0] * v[0] - u[1] * v[1], u[1] * v[0] + u[0] * v[1]


def mult(k, u):
    return k * u[0], k * u[1]


def sq(u):
    return u[0] ** 2 + u[1] ** 2


def dot(a, b):
    return plus(times(conj(a[0]), b[0]), times(conj(a[1]), b[1]))


def unpack(rec):
    inputs = [Fraction(t) for z in rec["S"] for t in z] + [Fraction(rec["delta"])]
    n = 2 * lcm(*(v.denominator for v in inputs))
    w = [int(v * n) for v in inputs]
    s = [(w[k], w[k + 1]) for k in range(0, 8, 2)]
    g = [Fraction(v) for v in rec["g"]]
    m = lcm(*(x.denominator for x in g))
    load = tuple(int(x * m) for x in g)
    must(Fraction(rec["tau2"]) == Fraction(1, 10))
    must(sq(load) < m * m and w[-1] >= 0 and len(inputs) == 9)
    return s, n, w[-1], load, m


def strict(A, L):
    # Check LL*I - A A* on *rows*, as opposed to the column test in replay.py.
    x, y = A[:2], A[2:]
    r = L * L - sum(map(sq, x))
    s = L * L - sum(map(sq, y))
    return r > 0 and s > 0 and r * s > sq(dot(x, y))


def point(data, p):
    S, n, d, g, m = data
    h = 10**14
    must(len(p) == 6 and all(type(x) is int for x in p))
    a, b, c = (tuple(p[i : i + 2]) for i in [0, 2, 4])
    X = [a, b, b, c]
    must(strict(X, h))
    must(
        strict(
            [minus(mult(n, t), mult(h, z)) for t, z in zip(X, S, strict=True)], d * h
        )
    )
    denom = minus((m * h, 0), times(g, c))
    numerator = plus(times(a, denom), times(g, times(b, b)))
    delta = 10 * sq(numerator) - h * h * sq(denom)
    must(sq(denom) > 0 and delta != 0)
    return "clear" if delta < 0 else "short"


def quad(data, cut):
    S, n, d, g, m = data
    must(sq(minus((m * n, 0), times(g, S[3]))) >= d * d * sq(g))
    sk = 0
    if cut == "reciprocal":
        # Take the incident vector with first coordinate one. Average the
        # two error Grams. Minimize its action over the free second output.
        a, b, c, f = S
        v = tuple((x + y) // 2 for x, y in zip(b, c))
        sk = sq(minus(b, v))
        must(sk <= d * d)
        S = [a, v, v, f]
        cut = [0, 0, 0, 0, 1, 0, 0, 0]
    must(len(cut) == 8 and all(type(t) is int for t in cut) and any(cut))

    # For each of the four homogeneous coefficients return the two columns
    # of the three wave maps Y, I+G Y, and Y-S(I+G Y) scaled by mn.
    def column(j, k):
        u = (int(j == 3 and k == 0), 0)
        v = (int(j == 3 and k == 1), 0)
        y = (int((k == 0 and j == 0) or (k == 1 and j == 1)), 0)
        z = (int((k == 0 and j == 1) or (k == 1 and j == 2)), 0)
        a, b = mult(m, u), plus(mult(m, v), times(g, z))
        out = (mult(n * m, y), mult(n * m, z))
        r = tuple(
            minus(out[i], plus(times(S[2 * i], a), times(S[2 * i + 1], b)))
            for i in (0, 1)
        )
        return out, (a, b), r

    L = [[column(j, k) for k in (0, 1)] for j in range(4)]
    H = [[(0, 0) for _ in range(4)] for _ in range(4)]
    for q in (0, 1):
        a, b, c, f = cut[4 * q : 4 * q + 4]
        must(a >= 0 and f >= 0 and a * f >= b * b + c * c)
        W = [[(a, 0), (b, c)], [(b, -c), (f, 0)]]
        for j in range(4):
            for k in range(4):
                t = (0, 0)
                for i in (0, 1):
                    for l in (0, 1):
                        z = dot(L[j][i][2 * q], L[k][l][2 * q])
                        z = minus(
                            z,
                            mult(
                                (d * d - sk) if q else (n * n),
                                dot(L[j][i][1], L[k][l][1]),
                            ),
                        )
                        t = plus(t, times(z, W[l][i]))
                H[j][k] = plus(H[j][k], t)
    must(all(H[j][k] == conj(H[k][j]) for j in range(4) for k in range(4)))
    for i in (1, 2):
        a, b = H[i][i]
        must(a >= 0 and b == 0)
        if a == 0:
            must(not any(sq(t) for t in H[i]))
        else:
            H = [
                [minus(mult(a, H[j][k]), times(H[j][i], H[i][k])) for k in range(4)]
                for j in range(4)
            ]
    a = H[0][0][0]
    c = H[3][3][0]
    must(a >= 0)
    return a, H[0][3], c


def positive(poly, l, r, m):
    a, b, c = poly
    if min(a * l * l + b * l * m + c * m * m, a * r * r + b * r * m + c * m * m) <= 0:
        return False
    if a > 0 and 2 * a * l <= -b * m <= 2 * a * r:
        return 4 * a * c > b * b
    return True


def cover(quads, sign):
    # y = sign * (3+i)/10 * (1+it)^2 / (1+t²), t from -1 to 1.
    polys = []
    for a, (x, y), c in quads:
        d = a + 10 * c
        v = sign * 2 * (3 * x + y)
        polys.append((d - v, sign * 4 * (3 * y - x), d + v))
    stack = [(-1, 1, 1)]
    count = 0
    while stack:
        l, r, m = stack.pop()
        count += 1
        must(count <= 10000 and m.bit_length() <= 128)
        if any(positive(p, l, r, m) for p in polys):
            continue
        mid = l + r
        must(any(positive(p, mid, mid, 2 * m) for p in polys))
        stack.extend([(2 * l, mid, 2 * m), (mid, 2 * r, 2 * m)])
    return count


def audit(record, evidence):
    x = unpack(record)
    code = json.dumps(
        record, sort_keys=True, ensure_ascii=True, separators=(",", ":")
    ).encode()
    must(evidence["bind"] == hashlib.sha256(code).hexdigest())
    must(evidence["v"] == "portbounds.disk.v1")
    must(set(evidence) == {"v", "bind", "label", "points", "cuts"})
    label = evidence["label"]
    points = [point(x, p) for p in evidence["points"]]
    cuts = evidence["cuts"]
    if label == "both":
        must(points == ["clear", "short"] and not cuts)
    elif label in ("clear", "short"):
        must(points == [label] and 0 < len(cuts) <= 64)
        quads = [quad(x, k) for k in cuts]
        return cover(quads, 1) + cover(quads, -1)
    elif label == "open":
        must(not points and not cuts)
    elif label == "empty":
        s, n, d, g, m = x
        must(not points)
        if cuts:
            must(len(cuts) == 1 and cuts[0] != "reciprocal")
            a, b, c = quad(x, cuts[0])
            must(c > 0 and ((a == 0 and sq(b) == 0) or a * c > sq(b)))
        else:
            p, q = s[:2], s[2:]
            u = (n + d) ** 2 - sum(map(sq, p))
            v = (n + d) ** 2 - sum(map(sq, q))
            must(
                min(u, v) < 0
                or u * v < sq(dot(p, q))
                or sq(minus(s[1], s[2])) > 4 * d * d
            )
    else:
        raise ValueError("unknown label")
    return 0
