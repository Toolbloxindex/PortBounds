# Discontinuity of the closest reciprocal contraction in two dimensions

## Setting and result

Use complex 2×2 matrices and unconjugated transpose. Let K={X:X=Xᵀ and ||X||₂≤1}, where ||·||₂ is the operator norm. A minimizer of ||S−X||₂ over X∈K exists by compactness. By [the projection theorem](RECIPROCAL.md) every nonsymmetric S has a unique minimizer, denoted Π(S). On this open set Π is continuous by uniqueness and compactness. The distance function itself is 1-Lipschitz by the triangle inequality.

At a symmetric S, let a≥b≥0 be its singular values. The limits of Π(Sₙ) as nonsymmetric Sₙ approach S are as follows.

* If a≤1 the sole limit is S.
* If a=b>1 the sole limit is S/a.
* If a>1 and a>b, use a unitary congruence S=U diag(a,b) Uᵀ. Put d=a−1. Define the complex disk intersection L={w:|w|≤1 and |w−b|≤d}. The minimizers at S are exactly U diag(1,w) Uᵀ for w∈L. **The set of limits from nonsymmetric inputs is exactly the image of the boundary ∂L.** Every boundary value is attained as a limit along a fixed purely skew direction, with the symmetric part of the input held fixed.

Consequently there is no continuous selection through any symmetric S with a>1 and a>b. This is a statement about the operator-norm objective. With a Frobenius distance to the same convex set the minimizer is unique and the projection is nonexpansive. Input convergence in any matrix norm is equivalent here. For any pair of limiting minimizers their distance in *any Schatten norm* is |w₁−w₂| since their difference has rank one. The skew approach paths below have operator distance ε, Frobenius distance √2 ε and nuclear distance 2ε from the limiting input.

## Proof

Compactness and continuity of distance imply any limit is a minimizer. For a≤1 the zero-distance solution is unique. For a=b>1 equality in the reverse triangle bound is forced along every input direction, so the sole contraction at minimum distance a−1 is S/a. Either unique solution is a limit along any nonsymmetric sequence approaching S.

Suppose a>1 and a>b. A unitary congruence reduces the problem to S=diag(a,b). For completeness, each simple positive singular value of a symmetric matrix has a uniquely determined rank-one contribution in the SVD. Transposing the decomposition gives another SVD, so each such contribution is itself symmetric. Its unit rank-one factor has the form uuᵀ after absorbing a scalar phase. These vectors are orthonormal, and if b=0 simply complete the first to a unitary basis. Congruence preserves the norm and symmetry constraint in both directions.

The distance to the contraction ball is d by the reverse triangle inequality, attained by clipping the singular values. Equality on the first coordinate vector forces Xe₁=e₁. Contractivity forces e₁*X=e₁*. Thus equality holds exactly at diag(1,w) for w∈L, all symmetric. The inequality b<a=1+d ensures this intersection has interior.

**No interior limit.** The four-case construction in RECIPROCAL.md shows that for every nonsymmetric input either its optimal X has two singular values equal to one, or the two singular values of its residual S−X coincide. In cases 1 to 3 the last real-coordinate residual column vanishes, giving equal residual singular values by the displayed identity there. Case 4 gives a real rank-one coordinate matrix of nuclear norm one, which implies a complex unitary X. These conditions form a closed union. At a limit diag(1,w), the first condition says |w|=1 and the second says |w−b|=d. These are precisely the two boundary arcs.

**The arc |w−b|=d.** Write J=[[0,1],[−1,0]]. Take |f|=1 with f²=(b−w)/d and consider Sε=diag(a,b)+ε fJ, ε>0. The proposed X=diag(1,w) has residual with orthogonal columns, each of length hypot(d,ε). Every feasible X' has residual norm at least hypot(d,ε) by the real-coordinate identity and the triangle inequality applied to its upper three rows, as in case 2 of the projection theorem. Hence X is the unique optimum for every ε>0. This covers any circle intersections too.

**The remaining arc |w|=1, |w−b|<d.** Choose |f|=1 with

    f² = (b−a w)/(a−b w).

The denominator is nonzero and both moduli agree. Use the same Sε. For all sufficiently small ε its singular values A>B>0 are distinct and its determinant ab+ε² f² is nonzero. Let ζ be the phase of that determinant. Write Sε=A P+B Q as a sum of the two rank-one SVD terms. In dimension two

    Q = ζ J conjugate(P) Jᵀ.

Indeed, the second columns of each of the two unitary singular-vector matrices are their first columns conjugated and rotated by J up to phases. The product of phases after conjugating the right factor is exactly ζ. Let δ=(P12−P21)/2. The skew coordinate of Q is ζ conjugate(δ), so

    ε f = Aδ+Bζ conjugate(δ),
    δ = ε(Af−Bζ conjugate(f))/(A²−B²) ≠ 0.

A candidate P+zQ is symmetric precisely for

    z = −δ/(ζ conjugate(δ)) = (Bζ−A f²)/(Aζ−B f²).

In particular |z|=1. As ε decreases, P tends to diag(1,0). If b>0 then ζ→1, so ζz tends to (b−a f²)/(a−b f²)=w. If b=0 then ζ=f², giving ζz→−f²=w as well. Hence P+zQ→diag(1,w). The residual has norm max(A−1,|B−z|). By |w−b|<d, for sufficiently small ε the second term is smaller than the first. This also holds if b=0, since then |B−z|→1<d. The candidate is a symmetric contraction attaining the unrestricted lower bound A−1, hence is the unique reciprocal minimizer. This proves the claimed limit for the full remaining arc. Conjugating back by U gives a pure skew perturbation since U J Uᵀ=det(U) J.

## Limit for any fixed direction

The preceding construction gives a direct formula for every pure skew orientation. In diagonal coordinates write u=f² with |f|=1. The limiting second coefficient is

    w = b−d u                       if |b−d u| ≤ 1,
    w = (b−a u)/(a−b u)             otherwise.

Indeed the first expression gives the optimum for all positive ε in its branch, while the second lies strictly inside the distance disk in its branch by the identity

    |(b−a u)/(a−b u) − b|² − d²
      = (b²−a²) (|b−d u|²−1) / |a−b u|².

The fractional transform is its own inverse. The formulas agree at the switching angles by substitution. They trace the boundary of the intersection, with the two antipodal directions f and −f having the same limit. The orientation map can be evaluated without sampling tiny perturbations.

## Exact size of the jump

Write Δ for the diameter of ∂L. If b=0 then Δ=2 min(1,d). If b²+d²≤1 then the two points b±id lie in both disks, so Δ=2d. If b²+1≤d² the two points ±i give Δ=2. Otherwise set

    x = (1+b²−d²)/(2b),      Δ = 2√(1−x²).

Here 0<x<b. Adding the two squared disk inequalities with weights 1−x/b and x/b gives |w−x|²≤1−x². The two circle intersections attain opposite endpoints of a diameter of this enclosing disk. Thus Δ is the largest possible distance between two limit projections. It is positive throughout a>1, a>b, and implies an unbounded local Lipschitz ratio between suitable nonsymmetric inputs as they converge to S.

## An exact 50 Ω decision counterexample

Use equal real 50 Ω references, matched load, and a 10 dB pointwise return-loss threshold. The test is |X11|²≤1/10. Define

    S = [[−13/40,−31/40],[−31/40,−13/40]],
    U = [[i,1],[i,−1]]/√2,   S = U diag(11/10,9/20) Uᵀ.

Here det(U)=−i, d=1/10, Δ=1/5. For **every** ε>0 the two nonsymmetric matrices S+εJ and S−iεJ have unique closest reciprocal contractions

    X₁ = U diag(1,11/20) Uᵀ,     X₂ = U diag(1,7/20) Uᵀ.

These follow from the first boundary arc with f=i and f=1 respectively. The input difference has operator norm √2 ε. Each minimum distance is √(1/100+ε²), while the output difference remains 1/5. The corresponding squared reflection coefficients are 81/1600 and 169/1600. They lie on opposite sides of 160/1600. Symmetrize-then-clip instead gives 121/1600 for both. The example is an exact property of the specified norm objective, with no conclusion about which matrix represents an actual physical device.
