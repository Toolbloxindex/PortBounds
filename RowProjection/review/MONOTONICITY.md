# Monotonicity of the trace of the short along a ray

Use the notation of the private row-projection note, with T=εF and ε>0. Restrict once to the joint row space of [A;F]. The top modulus D=|A| may be singular, but D²+F*F is positive definite in this domain. Write Z for an orthonormal basis of ker F, q its dimension and W=Z*D²Z. If q=0 take all traces to be zero. Otherwise W and Z*D Z are positive definite. The trace criterion becomes

    Hε=(D²+ε²F*F)¹ᐟ²,
    γε=tr[W (Z*Hε Z)⁻¹].

The function is nonincreasing on ε>0. It is constant exactly when ker F reduces D and strictly decreasing otherwise. Its limits at zero and infinity are

    γ₀=tr[W(Z*D Z)⁻¹],       γ∞=tr √W=||AZ||*.

## Proof

For t>s≥0, Ht≥Hs by operator monotonicity of square root, so inverse order of the positive compressions and W>0 give γt≤γs. If equality holds the compressed inverses agree, since a positive semidefinite difference of trace zero against W>0 must vanish. Hence Z*(Ht−Hs)Z=0 and positivity forces (Ht−Hs)Z=0. Since Ht²Z=Hs²Z, one also has (Ht−Hs)Hs Z=0. On any w in the range of Hs Z,

    0=||Ht w||²−||Hs w||²=(t²−s²)||F w||².

Thus Hs preserves ker F, and so do Hs², D² and D. These are Hermitian, so the subspace reduces each of them. Conversely reduction makes the compressed square root independent of ε.

The zero limit follows by continuity. In the splitting ker F and its orthogonal complement write Hε=[P,Q;Q*,R] with Q rectangular. Its square gives

    P²+QQ*=W,       P Q+Q R=(D²)12.

When the complement is nonempty, R≥ε times the restriction of |F| to that complement. Thus λmin(R)≥c ε for some c>0. Diagonalizing P and R on their separate domains, the Sylvester equation gives ||Q||F≤||(D²)12||F/(c ε). Therefore Q→0 and P→√W. This proves the claimed limit and even γε−γ∞=O(ε⁻²), since inverse and positive square root are smooth near positive definite W and √W.

## Consequence for uniqueness

For ||A||*>1 multiple optima occur precisely when q≥2 and γε>1 by the main note's theorem. For fixed A,F the positive-radius family can therefore switch from nonuniqueness to uniqueness at most once. In the strictly decreasing case a positive finite crossing occurs exactly when γ₀>1>γ∞. Equality at zero implies uniqueness for all positive radii. Equality only at infinity implies nonuniqueness at every positive radius if q≥2. The constant case is decided directly from γ₀. These statements concern the norm budget one and a fixed ray, not arbitrary changes of direction.
