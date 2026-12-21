"""Rational primal and lower certificates for both endpoint failures."""

from rational import *
from math import isqrt


def sqrt_bounds(x):
    assert x >= 0
    m = 10**22
    a = F(isqrt(x.numerator * m * m // x.denominator), m)
    b = a + F(1, m)
    assert a * a <= x < b * b
    return a, b


def norm_bounds(m):
    # For two columns, ||M||_*² = trace Gram + twice the square root of its determinant.
    g = gram(m)
    e, f = sqrt_bounds(det2(g))
    return sqrt_bounds(tr(g) + 2 * e)[0], sqrt_bounds(tr(g) + 2 * f)[1]


def example(t, q, r, s, c):
    # U has one isometric and one diminished direction, completed by V.
    u = diag([1, c[0]])
    v = [[F(0), c[1]]]
    assert gram(u + v) == eye(2)
    p = [[q, r], [r, s]]
    w = diag([1, 0])
    l = add(p, w)
    assert positive(p, True) and positive(l, True)
    assert mul(v, w) == zero(1, 2)
    a = mul(u, l)
    b = mul(u, w)
    t1 = mul(v, l)
    t2 = times(t, p)
    bottom = t1 + t2
    S = gram(bottom)
    X = gram(t1)
    assert X != zero(2, 2) and X != S and positive(X) and positive(sub(S, X), True)
    assert mul(S, X) != mul(X, S)
    assert check_norm(a + t1, l) == tr(p) + 1
    assert check_norm(b, w) == 1
    assert check_norm(sub(a, b) + t1, p) == tr(p)
    assert check_norm(t2, t2) == t * tr(p)
    # The full squared residual has a known modulus squared up to a scalar.
    z = sub(a, b) + bottom
    assert gram(z) == times(1 + t * t, gram(p))
    squared = (1 + t * t) * tr(p) ** 2
    assert squared == (tr(l) - 1) ** 2 + tr(t2) ** 2
    assert mul(a, inv(l), w) == b and mul(X, inv(l), w) == zero(2, 2)
    la, ua = norm_bounds(a)
    ld, ud = norm_bounds(bottom)
    lm, um = norm_bounds(a + bottom)
    assert la > 1 and lm > 1
    assert (ua - 1) ** 2 + ud**2 < squared
    assert (um - 1) ** 2 < squared
    return squared, [(float(la - 1) ** 2 + float(ld) ** 2) ** 0.5, float(lm - 1)]


def main():
    if not __debug__:
        raise SystemExit("enable assertions")
    k = 0
    for t in (F(3, 4), F(5, 12), F(8, 15)):
        for q, r, s in [
            (F(1), F(1, 2), F(1)),
            (F(5, 4), F(1, 4), F(5, 4)),
            (F(3, 5), F(1, 5), F(3, 5)),
        ]:
            for c in [(F(3, 5), F(4, 5)), (F(5, 13), F(12, 13))]:
                x, e = example(t, q, r, s, c)
                if k == 0:
                    assert x == F(25, 4)
                    print("Example 1. Squared optimum", x, "endpoint distances", e)
                k += 1
    print(k, "rational noncommuting examples. Both endpoint formulas strict.")


if __name__ == "__main__":
    main()
