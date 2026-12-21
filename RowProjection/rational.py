"""Tiny exact real matrix primitives. All scalars are Fractions."""

from fractions import Fraction as F


def tr(x):
    return sum(r[i] for i, r in enumerate(x))


def diag(d):
    return [[F(v) if i == j else F(0) for i in range(len(d))] for j, v in enumerate(d)]


def eye(n):
    return diag([1] * n)


def zero(m, n):
    return [[F(0)] * n for _ in range(m)]


def adj(x):
    return [list(r) for r in zip(*x, strict=True)]


def add(x, y, t=1):
    return [
        [a + t * b for a, b in zip(u, v, strict=True)]
        for u, v in zip(x, y, strict=True)
    ]


def sub(x, y):
    return add(x, y, -1)


def times(c, x):
    return [[c * v for v in r] for r in x]


def mul(x, *xs):
    for y in xs:
        assert len(y) == len(x[0])
        x = [[sum(a * b for a, b in zip(u, v, strict=True)) for v in adj(y)] for u in x]
    return x


def gram(x):
    return mul(adj(x), x)


def stack(a, b, c, d):
    assert (
        len(a) == len(b)
        and len(c) == len(d)
        and len(a[0]) == len(c[0])
        and len(b[0]) == len(d[0])
    )
    return [x + y for x, y in zip(a + c, b + d, strict=True)]


def eliminate(x):
    a = [[F(c) for c in r] for r in x]
    m, n = len(a), len(a[0])
    i = 0
    for j in range(n):
        if i == m:
            break
        k = next((k for k in range(i, m) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        a[i] = [c / a[i][j] for c in a[i]]
        for k in range(m):
            if k != i and a[k][j]:
                a[k] = [v - a[k][j] * c for v, c in zip(a[k], a[i], strict=True)]
        i += 1
    return i, a


def rank(x):
    return eliminate(x)[0]


def inv(x):
    n = len(x)
    _, r = eliminate([u + v for u, v in zip(x, eye(n), strict=True)])
    assert [a[:n] for a in r] == eye(n)
    return [a[n:] for a in r]


def positive(x, strict=False):
    if x != adj(x):
        return False
    a = x
    while a:
        d = a[0][0]
        if d < 0 or (strict and d == 0):
            return False
        if d == 0:
            if any(a[0]):
                return False
            a = [r[1:] for r in a[1:]]
        else:
            a = [
                [a[i][j] - a[i][0] * a[0][j] / d for j in range(1, len(a))]
                for i in range(1, len(a))
            ]
    return True


def det2(x):
    assert len(x) == len(x[0]) == 2
    return x[0][0] * x[1][1] - x[0][1] * x[1][0]


def check_norm(x, h):
    assert positive(h) and gram(x) == gram(h)
    return tr(h)
