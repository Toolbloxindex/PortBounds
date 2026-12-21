"""An exact rational simultaneous-load construction. Standard library only.

All polynomial coefficients are real rationals, low degree first.
Complex rational boundary data use pairs of fractions. The construction builds
the interpolant in s. Pole location follows from the positive-real F proof.
"""

from fractions import Fraction as Q
from itertools import zip_longest
from math import gcd, isqrt, lcm


class P(tuple):
    """Polynomial with real scalar coefficients."""

    def __new__(cls, values=(0,)):
        a = list(values) or [0]
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        assert all(type(u) in (int, Q) for u in a)
        return tuple.__new__(cls, a)

    def __add__(self, p):
        if not isinstance(p, P):
            p = P([p])
        return P(a + b for a, b in zip_longest(self, p, fillvalue=0))

    __radd__ = __add__

    def __neg__(self):
        return P(-v for v in self)

    def __sub__(self, p):
        return self + (-p)

    def __rsub__(self, p):
        return -self + p

    def __mul__(self, p):
        if not isinstance(p, P):
            return P(x * p for x in self)
        y = [0] * (len(self) + len(p) - 1)
        for k, a in enumerate(self):
            if a:
                for j, b in enumerate(p):
                    if b:
                        y[k + j] += a * b
        return P(y)

    __rmul__ = __mul__

    def square(self):
        return self * self

    def at(self, x):
        u = 0
        for c in reversed(self):
            u = u * x + c
        return u

    def boundary(self, w):
        return (P(self[::2]).at(-w * w), w * P(self[1::2]).at(-w * w))

    def norm(self):
        # |p(i*w)|² as a polynomial in t=w².
        h = self * P(v if i % 2 == 0 else -v for i, v in enumerate(self))
        assert not any(h[1::2])
        return P(v if i % 2 == 0 else -v for i, v in enumerate(h[::2]))

    def remove(self, x):
        if len(self) == 1:
            raise ValueError("constant")
        t = []
        k = 0
        for u in self[:0:-1]:
            k = k * x + u
            t.append(k)
        assert k * x + self[0] == 0
        return P(reversed(t))

    def derivative(self):
        return P(i * x for i, x in enumerate(self) if i)


S = P([0, 1])
T = S * S
ONE = P([1])
ZERO = (Q(0), Q(0))


def plus(a, b):
    return a[0] + b[0], a[1] + b[1]


def times(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def bar(a):
    return a[0], -a[1]


def size(a):
    return a[0] * a[0] + a[1] * a[1]


def multiply(a, q):
    return a[0] * q, a[1] * q


def div(a, b):
    return multiply(times(a, bar(b)), Q(1, size(b)))


def cap2(x, g):
    a, b, c = x
    den = plus((Q(1), 0), multiply(c, -g))
    return size(plus(a, div(multiply(times(b, b), g), den)))


def contractive(x):
    a, b, c = x
    det = plus(times(a, c), multiply(times(b, b), -1))
    u, v, w = map(size, x)
    return u + v <= 1 and w + v <= 1 and 1 - u - 2 * v - w + size(det) >= 0


def integerize(polys):
    k = lcm(*(x.denominator for p in polys for x in p))
    raw = [[int(v * k) for v in p] for p in polys]
    factor = gcd(*(a for p in raw for a in p))
    return tuple(P(v // factor for v in p) for p in raw)


def build(data):
    """data maps nonnegative rational frequencies to (a,b,c). Infinity is zero."""
    if not data or any(not isinstance(f, (int, Q)) or f < 0 for f in data):
        raise ValueError("use nonnegative rational angular frequencies")
    if 0 in data and any(y for x, y in data[0]):
        raise ValueError("non-real DC")
    if not all(contractive(x) for x in data.values()):
        raise ValueError("inadmissible")
    signed = sorted(set(data) | {-w for w in data})
    m = len(signed)
    p = S if 0 in data else ONE
    for w in data:
        if w:
            p = p * (T + w * w)
    L = p * S + p.derivative()  # F=L/p
    normbound = Q(2 * m)
    a = b = c0 = c1 = P()
    for w, (aa, bb, cc) in data.items():
        # N_j p² and N_{−j} p² folded into real-coefficient sums.
        if w:
            rho = w - sum(Q(1, w - h) for h in signed if w != h)
            normbound += 4 * rho * rho
            t = S if 0 in data else ONE
            for other in data:
                if other and other != w:
                    t = t * (T + other * other)
            u = t * S
            v = t * w
            re = 2 * (u * u - v * v - 2 * rho * v * p)
            im = -4 * (u * v + rho * u * p)
        else:
            re = P(p[1:]).square()
            im = P()

        def card(x, re=re, im=im):
            return re * x[0] + im * x[1]

        a += card(aa)
        b += card(bb)
        if size(cc) == 1:
            c1 += card(cc)
        else:
            c0 += card(cc)
    M = isqrt(normbound.numerator // normbound.denominator) + 1
    assert M * M > normbound
    K = 2 * M
    while any(
        size(c) < 1 and size(c) * (K + 2 * M) ** 2 >= K * K for _, _, c in data.values()
    ):
        K *= 2
    r = L + p * K
    gamma = L + p * (K + 2 * M)
    h = (L + p * M).square() * r
    core = integerize([a * gamma, b * gamma, c0 * gamma + c1 * r, h])
    return M, K, L, p, core


def damp(parts, d):
    _m, _k, L, p, (a, b, c, h) = parts
    if d == 0:
        return a, b, c, h
    if d < 0:
        raise ValueError("damping must be positive")
    R = L + p * d
    return integerize([a * L * L, b * L * R, c * R * R, h * R * R])


def validate_nodes(model, data):
    degree = 5 * (1 + len(set(data) | {-w for w in data}))
    a, b, c, h = model
    assert len(h) - 1 <= degree and max(len(a), len(b), len(c)) < len(h)
    for w, x in data.items():
        for q, ref in [(w, x), (-w, tuple(map(bar, x)))]:
            v = h.boundary(q)
            assert size(v) > 0
            assert tuple(div(p.boundary(q), v) for p in (a, b, c)) == ref


def inequalities(model, caps):
    """Necessary and sufficient signs for the whole imaginary axis."""
    a, b, c, h = model
    w = h.norm()
    x, y, z = a.norm(), b.norm(), c.norm()
    yield "external", w - x - y
    yield "internal", w - y - z
    yield "determinant", w * (w - x - 2 * y - z) + (a * c - b * b).norm()
    for g, tau2 in caps.items():
        J = g.denominator * h - g.numerator * c
        lead = a * J + g.numerator * b * b
        yield (
            "load " + str(g),
            tau2.numerator * w * J.norm() - tau2.denominator * lead.norm(),
        )


def positive_axis(p, knots, max_depth=34):
    """Prove nonnegativity in t=w² by exact homographic substitutions.

    After removing known contacts, split the positive line using t=x/(2+x)
    and t=1+2x. Multiplying by the positive denominator to the current
    degree gives two integer polynomials again. A negative end value proves
    failure. Nonnegative coefficients on each patch certify the entire line.
    """
    if p == P():
        return True, 0, 0
    for root in sorted(set([0] + [v * v for v in knots])):
        k = 0
        while len(p) > 1 and p.at(root) == 0:
            p = p.remove(root)
            k += 1
        if root != 0 and k % 2:
            return False, 0, 0
    p = integerize([p])[0]
    stack = [(p, 0)]
    depth = leaves = 0
    while stack:
        cur, d = stack.pop()
        if cur[0] < 0 or cur[-1] < 0 or sum(cur) < 0:
            return False, depth, leaves
        if min(cur) >= 0:
            leaves += 1
            depth = max(depth, d)
            continue
        if d >= max_depth:
            raise ArithmeticError("indeterminate sign")
        left, right = patches(cur)
        stack.extend([(left, d + 1), (right, d + 1)])
    return True, depth, leaves


def patches(poly):
    def shift(a):
        v = list(a)
        for k in range(len(v) - 2, -1, -1):
            for i in range(k, len(v) - 1):
                v[i] += v[i + 1]
        return [y << j for j, y in enumerate(v)]

    return P(reversed(shift(poly[::-1]))), P(shift(poly))
