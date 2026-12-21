# A rank distinction for real two-column matrices

This result is independent of the physical interpretation of the complex problem. Work with the nuclear norm ||·||* (sum of singular values). Fix m≥2, k≥1. For a real matrix with m+k rows and two columns, consider

    minimize || [A−B ; T] ||*   over B∈ℝ^(m×2), ||B||*≤1.

Here A is the top block and T∈ℝ^(k×2) is the bottom block. Equivalently, approximate [A;T] by a matrix of nuclear norm at most one whose last k rows vanish.

## Theorem

For every T≠0 the optimum B is unique. At T=0 let s≥r≥0 be the singular values of A and write A=U diag(s,r) Vᵀ with U an isometry and V orthogonal.

* If s+r≤1 then the unique optimum is A. If s+r>1 and r=0 the unique optimum is U diag(1,0) Vᵀ.
* If s+r>1 and r>0 put a=s+r, b=s−r, d=a−1. For |w|≤1 and |w−b|≤d define

      B(w) = (1/2) U [[1+Re w, Im w],[Im w,1−Re w]] Vᵀ.

  These are exactly the minimizers at T=0. As (A',T)→(A,0) through nonzero **rank-one** T, the cluster set of unique minimizers is the boundary of this lens. Through **rank-two** T, possible when k≥2, the cluster set is the entire lens, including the interior. Each interior minimizer occurs identically along a fixed full-rank direction T=εT₀ at fixed A. Every boundary value is a limit along a fixed rank-one direction, also at fixed A.

The nuclear distance between B(w₁) and B(w₂) equals |w₁−w₂|, the Frobenius distance is |w₁−w₂|/√2, and the operator distance is |w₁−w₂|/2. All norms induce the same convergence in these fixed dimensions.

## Reduction and equality cases

Every optimizer has columns in the column space of A. Otherwise, replacing B by its orthogonal projection onto that space preserves feasibility and removes a nonzero positive semidefinite term from the residual Gram matrix. At least one ordered eigenvalue strictly decreases and neither increases, so the sum of their square roots strictly decreases. When rank A<2 one can pad its orthonormal basis by a second arbitrary column. We may therefore reduce to the top 2×2 block diag(s,r) by orthogonal transformations. Apply the same right orthogonal transformation V to the bottom block.

At T=0 the distance is max(0,s+r−1) by the triangle inequality and radial scaling. For s+r>1 equality requires the top candidate C=UᵀB V and its residual diag(s,r)−C both be positive semidefinite, with tr C=1. Indeed, the trace is bounded by the nuclear norm, and equality forces the two singular vectors in each nonzero rank-one term to agree. These two positive semidefinite conditions are |w|≤1 and |w−b|≤d in the displayed coordinates. The distance claims follow by squaring the 2×2 difference.

## Rank one

Rotate the bottom rows so that only one is nonzero. The top block now has columns p,r'∈ℝ² and the remaining row is [x,y]. Pad the top block by a third zero row and identify it with the complex symmetric matrix C(p+i r') from [the projection theorem](RECIPROCAL.md). The last row corresponds to adding (x+i y)J. The norm identity there remains valid, because the two Gram invariants on the real side equal those of the complex determinant and squared Frobenius norm after the change of variables. Explicitly, with complex coordinates z for every row including x+i y, the complex 2×2 determinant is ∑ zⱼ² and half the squared Frobenius norm is ∑|zⱼ|².

The unrestricted complex symmetric projection cannot benefit from the extra third top row by the strict projection argument. Thus the unique optimizer theorem applies whenever the last row is nonzero. For diag(s,r) the mapped symmetric input is diag(s−r,s+r)=diag(b,a). The mapped B(w) is diag(w,1). A coordinate swap puts these in the order of [the limit theorem](LIMITS.md) and changes only the sign of the skew perturbation, which leaves its squared phase unchanged. Therefore all boundary limits are realized at fixed A. For varying A' one can use a fixed two-dimensional ambient subspace in the limit by choosing singular coordinates for each A' and taking a convergent subsequence of both orthogonal bases. In the repeated case s=r this does not change boundary membership since the closed conditions that C or its residual has determinant zero are intrinsic. Equivalently the conditions are rank loss of B or A−B. This rules out interior limits for all rank-one paths.

## Rank two

For full column rank T suppose two distinct optimizers exist. A dual matrix W of operator norm at most one attaining the nuclear norm of the midpoint residual must also attain equality on each endpoint residual. For each endpoint Z=[A−B;T], equality forces W to map each right singular vector to its associated left singular vector. Full column rank of Z yields Z=W H for positive definite H=(ZᵀZ)^(1/2). Since the bottom block W₀ satisfies T=W₀H, it has full column rank. This determines H uniquely from W₀ and T, so the endpoints agree.

For any strict interior w, write C=UᵀB(w)V and E=diag(s,r)−C. Both C and E are positive definite. Choose a k×2 isometry L and take T=ε L E Vᵀ. The candidate residual is [U;εL] E Vᵀ and has nuclear norm √(1+ε²) tr E. The dual matrix [U;εL] Vᵀ/√(1+ε²) has operator norm one. Its top block pairs maximally over the nuclear ball with B(w), since tr C=1. It therefore supplies the matching lower bound for every feasible candidate. Rank-two uniqueness makes this the only minimizer at every ε>0. Approximating boundary points by interior ones gives the whole lens as a cluster set. No other limits are possible by compactness.

The rank-two statement has no direct analogue for the original complex 2×2 reciprocal problem, which supplies a single bottom row.
