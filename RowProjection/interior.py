"""Supplementary exact check of a noncommuting relative-interior optimum."""

from rational import *


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    t = F(3, 4)
    q = F(5, 4)
    W = diag([1, 0, 0])
    U = diag([1, F(3, 5), F(5, 13)])
    V = [[F(0), F(4, 5), F(0)], [F(0), F(0), F(12, 13)]]
    J = [[F(1, 2), F(0)], [F(1), F(0)], [F(0), F(1)]]
    D = [[F(1), F(1, 2)], [F(1, 2), F(1)]]
    P = mul(J, D, adj(J))
    L = add(P, W)
    assert gram(U + V) == eye(3)
    assert positive(P) and rank(P) == 2 and positive(L, True)
    A, B = mul(U, L), mul(U, W)
    T1, T2 = mul(V, P), times(t, P)
    T = T1 + T2
    S, X = gram(T), gram(T1)
    assert rank(T) == rank(X) == rank(sub(S, X)) == 2
    assert positive(X) and positive(sub(S, X))
    assert mul(X, S) != mul(S, X)
    Z = sub(A, B) + T
    assert positive(W) and check_norm(B, W) == 1
    assert A[0][0] > 1
    assert check_norm(Z, times(q, P)) == q * tr(P)
    assert check_norm(A + T1, L) == 1 + tr(P)
    assert check_norm(T2, T2) == t * tr(P)
    assert (tr(L) - 1) ** 2 + tr(T2) ** 2 == (q * tr(P)) ** 2
    assert mul(A, inv(L), W) == B and mul(X, inv(L), W) == zero(3, 3)
    # Strictness witnesses. S is not proportional to P^2, so the stack
    # inequality with X=0 cannot be tight. For X=S, equality in the
    # triangle inequality would require a common isometry on two supports.
    assert mul(S, P) != mul(P, S)
    assert mul(W, P) != zero(3, 3) and q > 1
    assert mul(W, gram(U), P) == mul(W, P)
    assert q * tr(P) == F(45, 16)
    print("Noncommuting interior on the support. True distance", q * tr(P))


if __name__ == "__main__":
    main()
