# Can measurement error change the answer?

Consider a complex scattering matrix S at one frequency. All examples use 50 Ω real reference impedances at both ports. A candidate X is reciprocal if X=Xᵀ and pointwise passive if ||X||₂≤1. For a real terminating resistance Z at port 2 write g=(Z−50)/(Z+50). More generally assume |g|<1. The input reflection at port 1 is

    Γ(X)=X11 + g X12 X21/(1−g X22).

This follows directly by terminating the outgoing port-2 wave with reflection g. The illustrative decision is |Γ(X)|²≤1/10, equivalent to at least 10 dB return loss. The error budget δ restricts ||X−S||₂≤δ. A decision is conditional on this deterministic budget and pointwise assumptions. It is not a probability, calibration statement or broadband realizability result.

## Exact outer disk

Put A=(S+Sᵀ)/2, t=|S12−S21|/2. For every symmetric X in budget,

    (X−A)*(X−A) ≤ (δ²−t²)I.

Indeed both X−S and X−Sᵀ have norm at most δ. Average their Gram matrices. This gives δ≥t and a radius τ=√(δ²−t²) for X about A. A stronger emptiness check is the [nearest reciprocal contraction](RECIPROCAL.md). If its distance exceeds δ there are no eligible candidates, so no return-loss label should be certified.

Ignoring pointwise passivity for now, let A=[[a,b],[b,d]]. Suppose g≠0 and τ<|1/g−d|. This excludes an internal load pole anywhere in the symmetric uncertainty ball. A target w is attained by a symmetric in-budget X **if and only if**

    σmin(diag(w,1/g)−A) ≤ τ.

For necessity put v=(1, g X21/(1−gX22))ᵀ. Then Xv=diag(w,1/g)v, so the perturbation must achieve at least that smallest singular value. For sufficiency choose a unit vector v of a smallest Takagi direction of B=diag(w,1/g)−A, meaning Bv=ζ conjugate(v), |ζ|=σmin(B). The first coordinate cannot vanish since |1/g−d|>τ. Complete v to a unitary W=[v,u] with determinant one. In these coordinates A'=WᵀAW, the skew term (S−A) is still sJ, where s=(S12−S21)/2 and J12=1,J21=−1. Set

    X' = A' + diag(ζ,ξ),    X = conjugate(W) X' W*.

The first coordinate enforces Xv=diag(w,1/g)v. Choose ξ=conjugate(ζ)s/conjugate(s) when s≠0 and zero otherwise. The residual X'−WᵀSW has orthogonal columns, with norm √(|ζ|²+t²). Thus there is exactly enough room to attain w. For g=0 the same argument takes v=e₁ and ζ=w−a, with no second diagonal pole to consider.

For g≠0 define v₀=1/g−d and P=|v₀|²−τ²>0. The sign of det(B*B−τ²I) decides the test, since its lower-right entry is positive. Completing the square gives the disk

    |w−h|≤r,      h=a+b² conjugate(v₀)/P,       r=τ(1+|b|²/P).

The matched case has h=a and r=τ. The largest possible reflection magnitude without the passivity constraint is |h|+r and the smallest is max(0,|h|−r). Hence a disk wholly inside or outside the specification circle certifies a label for all eligible reciprocal contractions. If the disk crosses the circle, passivity may still exclude one side.

## Completing an explicit passive witness

At fixed v and ζ, the lower-right entry remains free. For a matrix [[p,q],[r,z]] to have norm at most R, put D=R²−|p|². If D>0 then |q|²,|r|²≤D and

    |z + conjugate(p) q r/D| ≤ R √((1−|q|²/D)(1−|r|²/D)).

This follows from the principal minors of R²I−M*M. If D=0 then q=r=0 is required and |z|≤R. The numerical search defers zero-slack cases. Applying the formula to X' and its residual gives two disks for ξ. The residual disk is centered at conjugate(ζ)s²/(δ²−|ζ|²) with radius δ(1−|s|²/(δ²−|ζ|²)). The unit contraction disk uses p=A'11+ζ, q=r=A'12 and z=A'22+ξ. Their intersection supplies a directly checkable passive matrix attaining w. For two disks with positive radii r₁,r₂ and centers c₁,c₂, the point (r₂c₁+r₁c₂)/(r₁+r₂) works whenever the disks overlap.

A particular choice of the phase of w or of incident direction v can fail. The search tries a few radial points and supplements this with projected-gradient search when requested. A failed search is inconclusive. The two matrices themselves certify ambiguity by direct substitution, without reliance on the optimization algorithm.

## Backward error and exact replay

Let δ* be the infimum of radii permitting both a passing and a failing reciprocal contraction. Any such pair can be joined by a segment of eligible matrices. The load denominator cannot vanish on that segment. Hence the threshold circle must be attained. A lower bound is the larger of the nearest-contraction distance and the first contact of the reciprocal disk with the threshold circle. The disk family is nested in the radius, so bisection locates this contact. For an upper bound take one candidate on each side and the larger of their two measured errors. The search uses a small strict margin around the threshold. It supplies brackets, not necessarily the exact optimum.

The two bundled cases verify the lower bounds without trusting floating-point bisection. At lower radius L write u=1/g−d, R=L²−t², P=|u|²−R and q=1/10. On |w|²=q the determinant above is B₀−2 Re(w C), where

    C  = P conjugate(a) + u conjugate(b²),
    B₀ = P(q+|a|²) + |b|⁴ + 2 Re(u a conjugate(b²)) − R(2|b|²+|u|²) + R².

If P>0, B₀>0 and B₀²>4q|C|² then the entire circle is excluded. The [standard-library checker](check_certificates.py) uses these rational inequalities together with exact Gram-minor tests for the supplied decimal matrices. It checks all 45 port-1 repeat differences at each example frequency. The shown dB values alone use floating point for readability.

## Why these are stress tests

The measured samples come from [Ausden et al.](https://doi.org/10.5281/zenodo.22658069). At each frequency the largest pairwise spectral distance among port-1 recontacts was used as the absolute error budget for a separate port-2 recontact. This observed spread is a sensitivity scale. It does not account for systematic calibration bias or state a probability of enclosing the true device. A valid uncertainty budget would need the laboratory's own supporting evidence. See [NIST's discussion of noise in scattering measurements](https://pmc.ncbi.nlm.nih.gov/articles/PMC8751672/) and [covariance-based treatment of S-parameter uncertainty](https://www.mdpi.com/1424-8220/24/11/3668) for different measurement-error questions.

Smallest singular values under symmetric perturbations are established [structured backward-error tools](https://perso.lip6.fr/Stef.Graillat/papers/RR-dali-2005-01.pdf#page=11). The one-free-entry disk is an instance of the [Davis–Kahan–Weinberger norm-completion framework](https://doi.org/10.1137/0719029). The contribution examined here is their use with the original nonsymmetric measurement, a simultaneous norm budget and passivity constraint, and independently replayable bounds. No priority claim is made for singular-value distance or matrix completion.
