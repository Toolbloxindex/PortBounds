# Feedback coordinates and exact exclusions for loaded reflection

Independent review of the director's rational transformation, 21 December 2026. All claims concern a single frequency in consistent power-wave coordinates. They assume a particular deterministic error radius. Validating such a radius experimentally or producing a causal broadband macromodel requires additional evidence.

**Verdict.** The transformation is sound. Under the stated convexity condition the PSD-weighted scalar disks are complete for strict exclusion of a point. Every attainable set separated from the threshold circle admits a finite disk certificate. One disk always suffices for strict separation on the high-reflection side. Exact equality needs care. A numerical optimizer that produces no certificate has established no label.

## Algebra and the necessary distinction between two pole conditions

Let X be a complex 2×2 matrix with X=Xᵀ, ||X||₂≤1 and ||X−S||₂≤δ, where S may be nonsymmetric. Put G=diag(0,g) with |g|<1. Then

    Y=X(I−GX)⁻¹,          X=Y(I+GY)⁻¹,
    y=Y11=X11+g X12 X21/(1−g X22).

Indeed b=Xa and u=a−Gb give b=Yu. The vector u=e₁ implements the termination. The two forms of push-through, X(I−GX)⁻¹=(I−XG)⁻¹X and its inverse, show that ordinary transpose symmetry is preserved in both directions. Complex g is allowed.

Define M_j(Y)=Y*Q_jY+Y*R_j+R_j*Y+P_j. The constraints are M_j(Y)≤0 in the Hermitian order, where

    Q₀=I−G*G,       R₀=−G*,        P₀=−I,
    N=I−SG,
    Q₁=N*N−δ²G*G,   R₁=−N*S−δ²G*, P₁=S*S−δ²I.

These follow by congruence with I+GY. Starting from a contraction X, the inverse I−GX exists by ||GX||₂<1. Conversely passivity in Y says Y*Y≤(I+GY)*(I+GY). A vector killed by I+GY would be killed by Y, forcing the vector itself to vanish. Thus this transformed set is exactly equivalent without extraneous solutions.

For convexity, Q₀>0 automatically. The upper-left entry of Q₁ is one and its scalar Schur complement is

    d=|1−g S22|²−δ²|g|².

Hence d≥0 suffices, including equality. In this case each M_j is convex in the matrix order, directly by the positive semidefinite Jensen difference. The feasible set is a compact convex set in the complex symmetric variables. Compactness also follows from the original contraction ball and the continuous transform. A Schur complement gives a linear matrix inequality by introducing −I as the lower-right block and Q_j¹ᐟ²Y in its lower-left corner. The disk method below avoids these square roots.

**Sharp uniform bound.** For every compatible S, the passivity and error conditions imply |S22|≤1+δ. Thus d≥0 automatically when |g|(1+2δ)≤1. This covers |g|≤1/3 and every δ≤1. It is also the sharp uniform convexity range for the whole transformed domain. To see the converse write g=r exp(iφ) with 0<r<1 and r(1+2δ)>1. Choose a real scalar s with

    max(1/r−δ,δ−1) < s < 1+δ.

Set S=diag(0,s exp(−iφ)). For diagonal candidates X=diag(0,x exp(−iφ)) the inequalities reduce to |x|≤1 and |x−s|≤δ. At x=s−δ the passivity inequality is strict. The error circle therefore contains a nontrivial arc inside the passive disk. Under the scalar map u=x/(1−rx), its error constraint becomes |(1−rs)u−s|²≤δ²|1+ru|². The coefficient of |u|² is strictly negative. The transformed error region is the exterior of a circle of positive radius, and the arc maps to its boundary. Two distinct points of this arc give a midpoint strictly inside that excluded circle, so the transformed diagonal slice is nonconvex. This is a counterexample for each pair (r,δ) beyond the uniform bound. Individual measured matrices can still have d≥0 outside that range.

**Counterexample outside the regime.** Take S=diag(0,1), g=4/5, δ=1/2. Then d<0 although every passive X has a well-defined termination. Both X±=diag(0,7/10±2i/5) are symmetric and feasible. Their transformed midpoint has Y22=45/74. It corresponds to X22=9/22 and violates the error radius. The full transformed domain need not be convex. This example does not assert that its scalar projection is nonconvex. Disk exclusions from individual convex weighted sums can remain valid even when d<0. The completeness proof below assumes d≥0.

## Exact family of outer disks

Write Y=[[y,z],[z,w]] and take two Hermitian positive semidefinite weights W₀,W₁, normalized if desired by tr(W₀+W₁)=1. Every eligible point obeys

    F_W(Y)=Σ_j tr(W_j M_j(Y)) ≤ 0.

A positive definite W₀ makes F_W a strictly convex coercive Hermitian quadratic in the three complex variables, because Q₀>0. For fixed y minimize it over z,w. Completing the square gives

    h_W(y)=a |y|²+2 Re(conj(b)y)+c,      a>0.

This is an enclosing disk, a point, or the empty set. All coefficients are rational in the real and imaginary parts of the data, weights, and δ² when these are rational. Degenerate weights can also be used if the completion is justified. They are unnecessary for strict exclusions.

**Completeness.** Let C be either a prescribed point or a closed bounded convex region in the y-plane disjoint from the attainable projection. Then

    η = min_{Y=Yᵀ, y∈C} max_j λmax(M_j(Y)) > 0.

The maximum is continuous and coercive, since it is at least half the trace of M₀, which grows quadratically. Therefore the minimum is attained and is strictly positive by disjointness. The maximum across the two matrix inequalities is equivalently max_W F_W(Y) under the joint trace normalization. The weights form a compact convex set. For fixed Y the expression is linear in W. For fixed W it is convex in the real and imaginary variables of Y. [Sion's minimax theorem](https://doi.org/10.2140/pjm.1958.8.171) interchanges the maximum and infimum. The maximum over W is attained by upper semicontinuity of the infimum of continuous linear functions. Hence a single pair of weights satisfies F_W(Y)≥η for all y∈C and all z,w.

Mix these weights with a sufficiently small positive amount of (I/4,I/4). That pair has a coercive quadratic bounded below on the entire space, so strict separation persists. Both weights are now positive definite. The completed coefficients depend continuously on them, and C is compact. Approximation by positive definite rational Hermitian matrices therefore preserves strict separation, with optional rational renormalization. This argument needs no strictly feasible measurement. It also works when the measurement set is empty by taking C to be the entire plane in the minimax step and then using continuity of the unconstrained quadratic minimum.

In particular the intersection of all these disks is precisely the attainable projection. For a strict high-reflection label choose C={|y|≤τ}, obtaining a single disjoint outer disk. For any strict separation of the attainable set from {|y|=τ}, separate each point of the circle. The strict exterior of each enclosing disk is open, so a finite subcover exists. A separately verified feasible X fixes the side. Convexity of the projection, or simply connectedness by continuous image of the original convex set, rules out feasible points on both sides without a threshold crossing.

When |y|=τ counts as passing, a tangent point can still give a uniform passing label. A strict-exclusion proof is incomplete in that situation. An infeasible sample needs its own label. A failure to find weights or witnesses within numerical tolerances or time limits should remain undecided.

### Exact circle test without trigonometry

For each weighted inequality substitute |y|²=τ². Each becomes a rational half-plane in (Re y,Im y) for rational input and τ². Let P be their intersection. The common disks meet the threshold circle exactly when P is nonempty and

    min_P |y|² ≤ τ² ≤ sup_P |y|².

Convexity makes the image of P under the continuous squared radius an interval. Eliminate constant inequalities first. Any violated constant makes P empty. The minimum, if P is nonempty, occurs among the feasible origin, orthogonal feet on individual supporting lines and intersections of nonparallel pairs. This follows by considering the active normals at the closest point. If no candidate is feasible then P is empty. The supremum is infinite if P has a nonzero recession direction. Test both perpendiculars to each remaining normal against all homogeneous inequalities. Any nontrivial proper polyhedral cone in the plane contains a nonzero boundary ray. With no remaining normals, P is the whole plane. For bounded P the maximum occurs at a vertex. Singletons and bounded segments are included by the same pair intersections. These tests require only rational operations and comparisons.

## Strict advantage over the scalar-wave baseline in an exact example

Take the synthetic symmetric matrix

    S=[[.3163, .9986],[.9986, −.313]],     g=0,    δ=.05,   τ²=.1.

The candidate X=(20/21)S is eligible. The first-column vector (.3163,.9486) has squared norm .99988765 and is exactly .05 from the measured column. It gives squared reflection .10004569, above threshold. Thus passivity and error tests on the loaded incident vector alone allow both labels, as do all nonnegative combinations of those scalar tests. Even the symmetry-only scalar disk permits the failing value by taking the symmetric correction with off-diagonal entries −.05 and zero diagonal entries. The earlier supporting-plane routine in ball.py returned a numerical upper bound .31664297 and left this case open.

Put t=.95 and W=[[1,k],[k,m]] with k=.15, m=.05. Use W₀=(1−t)W and W₁=tW. Weighted addition and completing the matrix square give

    tr W (X−tS)*(X−tS) ≤ tr W [(1−t+tδ²)I−t(1−t)S*S].

Write the symmetric difference as [[p,q],[q,r]]. Minimizing the left side over r gives the coefficient 1+m−k²/m on |q|². Minimizing next over q leaves χ|p|² for χ=1−k²/(1+m−k²/m)=77/80. Therefore

    |y−60097/200000|² ≤ 22649643/96250000000.

The resulting bound is |y|<.315826, strictly below the threshold. This synthetic example was sought specifically to distinguish methods. It demonstrates a strict separation in capability, with no inference about the prevalence of such cases.

Run Python with assertions enabled on [rf_feedback.py](rf_feedback.py) to verify both examples by exact fractions. The [receipt](rf_feedback.log) is independent of BLAS, optimizer tolerances and the earlier projection solver. The adversarial grid search is recorded separately in find_rf_counter.py, find_rf_counter.log and rf_control.log.

## Closest precedents and the boundary of this review

* Fractional transformations of operator balls are classical. See [Shmul'yan (1968)](https://www.mathnet.ru/eng/sm4060) and [Harris on operator-valued Hermitian forms](https://www.ms.uky.edu/~larry/paper.dir/frac.pdf). [Rotkowitz and Lall, Sections III and V](https://mcrotk.github.io/publications/tac06_repub.pdf) treat feedback invariance, including symmetry for a symmetric plant. The transpose-preserving change of coordinates should carry no standalone novelty claim.
* [Van Waarde et al.](https://doi.org/10.1137/22M1486807) develop quadratic matrix inequality methods for data-based control, including comparisons with the full-block S-procedure. [Shakouri et al.](https://arxiv.org/abs/2403.05315) determine radii and centers for sets given by quadratic matrix inequalities. PSD trace scalarization, square completion and convex minimax are established tools. A general semidefinite solver on the transformed constraints is a natural computational competitor.
* [Yannopoulou and Zimourtopoulos](https://www.ftpj.otoiser.org/papers/01.3-VNA-UNCERTAINTY-PART-2-FULL-TWO-PORT-CALIBRATION-43-132-1-PB.pdf) study uncertainty propagation with complex differentials through two-port calibration. [NIST on scattering measurement noise](https://www.nist.gov/publications/noise-influence-scattering-parameter-measurements) and [covariance-based calculations](https://pmc.ncbi.nlm.nih.gov/articles/PMC11175335/) address the origin and propagation of measurement uncertainty. A conditional operator-norm radius does not replace either analysis.
* [Carlucci, Bradde and Grivet-Talocia](https://doi.org/10.1109/TCPMT.2024.3407526) explicitly address the effect of termination on errors after enforcing passivity of rational macromodels. Their method penalizes loading sensitivity while perturbing residues. The decision here fixes the load, varies all entries of a single-frequency reciprocal contractive candidate around a possibly nonsymmetric measured matrix, and asks whether every such candidate has the same threshold label.

The literature search included operator balls and linear fractional maps, quadratic invariance, full-block multipliers, matrix uncertainty, uncertainty disks, passivity enforcement under varying loads, worst-case reflection coefficients and VNA error regions. I did not identify this combined decision with a finite rational disk certificate in the sources inspected. The general machinery has clear antecedents. The defensible research question concerns verifiable, useful decisions and computational cost against existing strong methods. This review offers no priority guarantee.
