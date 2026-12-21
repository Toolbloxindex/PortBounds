# Closest reciprocal contraction of a complex two-port

At a single frequency let S be complex 2×2. Equal real port impedances and power-wave normalization are assumed. Write ||·||₂ for largest singular value. The problem is

    D(S) = min ||S − X||₂   subject to   X = Xᵀ,  ||X||₂ ≤ 1.

The transpose is unconjugated. The norm measures largest outgoing wave-vector error over all incoming waves of unit size. There is no frequency coupling. In particular this optimization does not imply a causal model or identify true hardware behavior.

## Uniqueness

If S is nonsymmetric the optimal X is unique. Here is a proof independent of the construction below. Write A=(S+Sᵀ)/2. The distance from S to the entire symmetric space is t=|S12−S21|/2, attained by A. This is unique since the squared Frobenius norm of any residual is 2t²+||A−X||F² and the operator norm is at least the Frobenius norm divided by √2.

Suppose two different optimal points X,Y exist, with midpoint M. Their common distance must exceed t. If ||M||₂<1 then moving M a little toward A decreases the distance while maintaining feasibility. Thus ||M||₂=1. The residual S−M also has norm D(S)>0. Equality in the triangle inequality for images of norm-attaining unit vectors shows Xv=Yv=Mv on a top right singular vector v of M. Applying the same argument to the adjoints gives (X−Y)*Mv=0. Likewise Xw=Yw for a top right singular vector w of S−M and (X−Y)*(S−M)w=0. The nonzero symmetric matrix X−Y has one-dimensional right kernel and left kernel spanned by the conjugate of that vector. Hence v,w are proportional and both M and S−M map v to a multiple of its conjugate, with orthogonal complement mapped to orthogonal complement. In a unitary basis with first column v both matrices are diagonal under unitary congruence. They are symmetric, contradicting nonsymmetric S. When S is already symmetric, clipping singular values supplies one optimum and uniqueness need not hold.

## A real coordinate map

Factor out a unit-magnitude global phase so that the skew part of S becomes tJ with t≥0 and J12=1, J21=−1, J11=J22=0. We restore this phase at the end. Write its symmetric part as

    C(q) = [[q1 + i q2, i q3], [i q3, q1 − i q2]],    q = p + i r ∈ ℂ³.

Thus q=((A11+A22)/2, (A11−A22)/(2i), A12/i). Throughout p and r are real. Let ||·||* denote the sum of singular values. A direct identity is

    ||C(p+i r) + tJ||₂ = || [p  r ; t  0] ||*.

The bracket on the right is a real 4×2 matrix. To see the identity, the determinant of the left matrix before taking its norm is qᵀq+t². Its squared Frobenius norm is twice L=||p||²+||r||²+t². Thus the squared left norm equals L+2√((||p||²+t²)||r||²−(p·r)²), the squared right nuclear norm.

Consequently choose real columns x,y to minimize ||[p−x  r−y ; t  0]||* subject to ||[x y]||*≤1. Then return C(x+i y) multiplied by the original phase.

## Closed form

Let R=||r||, e=r/R, h=p·e, w=p−he, Q=||w||. If R=0 choose e along p, or any unit vector when p=0. Put

    ρ = hypot(h,Q+R),   m = hypot(Q,t),   H = hypot(h,R+m).

These are respectively the norm of the symmetric part, an auxiliary radius and the norm of the input. All divisions by Q below use a zero perpendicular contribution when Q=0.

1. If ρ≤1 return x=p, y=r with D=t.
2. If (Q+R)/ρ ≥ R return x=(h/ρ)e+((Q+R)/ρ−R) w/Q, y=r with D=hypot(ρ−1,t).
3. Otherwise set c=√max(0,1−R²). If R<1 and R(|h|−c)≤c m return x=sign(h)c e, y=r with D=√((|h|−c)²+Q²+t²).
4. In all remaining cases return x=(h/H)e, y=((R+m)/H)e with D=H−1.

## Optimality

Case 1 uses the distance to the symmetric space. Case 2 has ||[x y]||*=1 and residual nuclear norm D. For every candidate, adding a last row [t 0] increases squared nuclear norm by at least t² by the identity. The upper three residual rows alone have nuclear norm at least ρ−1 by the triangle inequality. These bounds are attained here.

In case 3 the perpendicular term of the previous projection would be negative. Thus R>0, c>0 and δ=|h|−c>0 with Rδ>c Q. The proposed [x y] is rank one of nuclear norm one. The residual has only its first column nonzero, of length D. We construct a matching support functional for a lower bound. Let f=sign(h)e, σ=sign(h), k=δ/(cD). The branch condition gives k≤1. Define a real 3×2 matrix B by

    B1=(δ f+w)/D,
    B2=σ( k R f − c w/(R D) ).

In the orthonormal directions (c,σR) and (R,−σc), B has orthogonal images k f and w/(R D). Thus ||B||₂=k, as Q/(R D)≤k by the branch condition. For G=I−BᵀB positive semidefinite, append the last row [G11,G12]/√G11 to B. The resulting 4×2 matrix W has ||W||₂≤1 by the Schur complement and its first column equals the normalized residual first column, since G11=t²/D². For t=0 omit this final row or take a limit. For any feasible x',y' the residual nuclear norm is at least

    ⟨W,[p r ; t 0]⟩ − ⟨B,[x' y']⟩ ≥ ⟨W,[p r ; t 0]⟩ − k.

The displayed candidate attains equality in both inequalities. The basic dual inequality used here follows by writing an SVD as a sum of rank-one terms and bounding each by the operator norm of the other factor.

Case 4 has ||[x y]||*=1. Put v=(R+m)/H. This branch guarantees R≥v. For R≥1 this is immediate, otherwise it follows from R|h|≥c(R+m). The residual second column is (R−v)e. Applying the identity its nuclear norm is hypot(h−h/H, R−v+m)=H−1, attaining the reverse triangle bound for the original problem.

The piecewise result uses constant work and square roots. The proof covers exact arithmetic. A floating-point implementation must handle zero components, closely repeated values, and uncertainty close to a requested threshold. The problem differs from the Frobenius criterion, whose solution is symmetrization followed by singular-value clipping.
