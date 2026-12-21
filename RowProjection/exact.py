"""Exact rational shorting and rank examples. Run without -O."""

from rational import *
from collections import Counter


def case(q, p, gamma, deficient):
    n = q + p
    # Block Cholesky construction with a prescribed short and nonzero coupling.
    d = diag([gamma / q] * q)
    K = [[F(i + j + 1, 2 * (n + 2)) for j in range(p)] for i in range(q)]
    e = diag([F(2 * i + 6, 3) for i in range(p)])
    h = stack(add(d, mul(K, e, adj(K))), mul(K, e), mul(e, adj(K)), e)
    assert positive(h, True)
    u = diag([1] * q + [0 if deficient and k == p - 1 else F(3, 5) for k in range(p)])
    v = diag([0] * q + [1 if deficient and k == p - 1 else F(4, 5) for k in range(p)])
    W = u + v
    a, t = mul(u, h), mul(v, h)
    assert gram(W) == eye(n) and gram(a + t) == gram(h)
    assert rank(a) == n - int(deficient) and rank(t) == p
    assert tr(a) > 1  # lower bound on nuclear norm by duality with I
    j = adj(eye(n)[:q])
    short = mul(j, inv(mul(adj(j), inv(h), j)), adj(j))
    assert short == diag([gamma / q] * q + [0] * p)
    assert positive(sub(h, short)) and rank(sub(h, short)) == p
    assert tr(short) == gamma
    assert mul(v, short) == zero(n, n)
    # Verify the H ker(T) representation using a nonorthonormal frame.
    z = mul(inv(h), j)
    assert rank(z) == q and mul(t, z) == zero(n, q)
    assert mul(h, z, inv(mul(adj(z), h, z)), adj(z), h) == short
    assert tr(mul(gram(mul(a, z)), inv(mul(adj(z), h, z)))) == gamma
    if gamma < 1:
        # The linear trace inequality excludes every triangle-equality candidate.
        return "strict"
    c = times(1 / gamma, short)

    def verify(x):
        b = mul(u, x)
        assert mul(v, x) == zero(n, n)
        assert check_norm(b, x) == 1
        assert check_norm(sub(a, b) + t, sub(h, x)) == tr(h) - 1

    verify(c)
    if gamma == 1:
        assert rank(sub(h, c)) == p
        return "threshold"
    if q == 1:
        return "single"
    r = F(1, 2 * q) * min(1, gamma - 1)
    change = diag([r, -r] + [0] * (n - 2))
    for k in (-1, 1):
        cand = add(c, change, k)
        verify(cand)
        assert cand != c and positive(sub(short, cand))
    return "multiple"


def main():
    rows = []
    for q, p in [(1, 1), (2, 1), (3, 2), (4, 1), (2, 3)]:
        for gamma in (F(4, 5), F(1), F(7, 5)):
            for deficient in (False, True) if p >= 2 else (False,):
                rows.append(case(q, p, gamma, deficient))
    assert len(rows) == 21 and set(rows) == {
        "strict",
        "threshold",
        "single",
        "multiple",
    }
    print("Exact Schur-complement tests", len(rows), dict(Counter(rows)))
    # Identity in three columns has d=2. At p=1 the residual cannot have rank
    # one because its spectrum lies in [0,1] and sums to two. At p=2 both
    # conditions for a cluster point require a rank-one trace-one projection.
    for p in (1, 2, 3):
        q = 3 - p
        a = eye(3)
        t = times(F(3, 4), eye(3)[q:])
        h = diag([1] * q + [F(5, 4)] * p)
        w = mul(a + t, inv(h))
        assert gram(w) == eye(3)
        assert tr(h) == q + F(5, 4) * p
        if q:
            for i in range(q):
                c = diag([int(j == i) for j in range(3)])
                assert check_norm(sub(a, c) + t, sub(h, c)) == tr(h) - 1
                assert mul(w, c) == c + zero(p, 3)
    print("I3 rank examples and rational witnesses verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
