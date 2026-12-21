# Audit of the finite tangent criterion

This checks the director's proposed general criterion independently. The [standing assumptions and cardinal functions](REVIEW.md) apply. The external and terminated port sets are fixed throughout. Let \(P\) be the orthogonal projection onto the external coordinates, and write
\[
 X=\begin{pmatrix}A&B\\ C&D\end{pmatrix},\qquad
 T_G(X)=A+B(I-GD)^{-1}GC .
\]
Each of finitely many constant matrix loads \(G\) has \(\|G\|<1\). Each upper cap applies on a closed band and is a positive constant. The following proof covers absolute values of entries of \(T_G\), scalar loaded reflections, and operator norms of \(T_G\). It also covers smooth positively homogeneous magnitude tests at their positive levels. It requires the same \(P\) for all tests. Loads may couple internal directions, even across a constant lossless subspace.

## Strictly proper case

Include \(X_\infty=0\). Require passivity of the samples and all incident cap inequalities. For every sample \(X_j\), use the local complex variable \(t=s-a_j\), or \(t=1/s\) at infinity, and the lossless right singular subspace \(V_j=\ker(I-X_j^*X_j)\). Seek symmetric matrices \(H_j\), real at the fixed nodes and conjugate at conjugate nodes, satisfying both conditions below.

1. The compression of \(-X_j^*H_j\) to \(V_j\) is Hermitian positive definite. The condition is void for the zero subspace.
2. On each side of an active band that approaches this sample, the derivative of the loaded test in the direction **into the band** is nonpositive, calculated on \(X_j+tH_j\). Write \(t=i\tau\) for the boundary and use \(\tau=\pm h,\ h\downarrow0\) as appropriate. For a smooth two-sided active cap this forces stationarity. An isolated allowed point has no side constraint. At infinity \(t=-i/\omega\), so use the corresponding reversed approach.

These conditions are necessary and sufficient for some stable real-rational symmetric strictly proper fit satisfying the caps. They do not prescribe exact final derivatives. The proof scales the trial derivatives and adds an external phase variation.

### Necessity

For an existing solution use the actual derivatives \(H_j\). At the local expansion \(X_j+tH_j+O(t^2)\), compress the passivity defect to \(V_j\). Nonnegativity on both imaginary directions makes the compressed coefficient of \(t\) Hermitian in the expression \(-X_j^*H_j\). Nonnegativity on the positive real direction makes it positive semidefinite.

If a unit vector \(v\in V_j\) is null for this compression, then \(f(s)=(X_jv)^* X(s)v\) has value one and zero first derivative at the knot. The [boundary argument](OBSTRUCTION.md) makes \(f\equiv1\). Equality in Cauchy–Schwarz then gives \(X(s)v=X_jv\) everywhere. Strict properness excludes this nonzero constant output. Thus the speed is strict. The cap derivatives are immediate necessary conditions.

### Sufficiency

Choose the rational cardinals \(\phi_j\) and \(M\) from [the direct proof](REVIEW.md). At each knot choose a sufficiently large positive multiplier \(h_j\) and let \(D_j=h_j H_j+2M X_j\). Then the compression of \(-X_j^*D_j\) to \(V_j\) is still strictly positive. Use matching multipliers at conjugate points.

For each \(j\), the affine map \(Y_j(u)=X_j+uD_j\) is contractive throughout \(\operatorname{Re}u\ge K|u|^2\) for all sufficiently large \(K\). To see this, decompose the defect of \(Y_j\) along \(V_j\oplus V_j^\perp\). If the least compressed speed is \(b>0\), its upper block is at least \((2b\operatorname{Re}u-\|D_j\|^2 |u|^2)I\). The complementary block stays above half its initial positive gap \(\gamma\) for sufficiently small \(|u|\), and the cross block is bounded by \(L|u|\). A Schur complement works whenever \(2bK>\|D_j\|^2+2L^2/\gamma\) and \(1/K\) is sufficiently small. Omit the absent block when either subspace has dimension zero. The disk condition implies \(|u|\le1/K\).

Now set \(u_j=t/(1+Kt)\) with a single \(K\) large enough for the finite collection. On the closed right half-plane \(\operatorname{Re}u_j-K|u_j|^2=\operatorname{Re}t/|1+Kt|^2\ge0\), including limits. The core
\[
 Y(s)=\sum_j \phi_j(s)\,Y_j(u_j(s))
\]
is passive by the boundary absolute sum bound and scalar maximum principle. It is real rational and symmetric. Each off-node term has a double zero, while the own derivative is \(D_j-2MX_j=h_j H_j\). Since the caps are constant, positive derivative scaling preserves the required signs.

The inverse in \(T_G\) is regular near every sample since \(\|G\|<1\). Hence for a smooth active cap the overshoot is \(O(|t|^2)\) on each allowed side. For the operator norm, apply the same reasoning to the top eigenvalue of \(T_G^*T_G\). At a repeated top eigenvalue its first directional derivative is the largest eigenvalue of the derivative compressed onto the top eigenspace. The complementary gap and a Schur complement bound the remainder from above by \(O(|t|^2)\). If that eigenspace is the entire space, the Taylor expansion itself gives the bound. Positivity of the cap permits taking the square root without losing the order.

Apply external attenuation \(Q_d=I-P+q_dP\) with \(q_d=F/(d+F)\), preserving the samples and passivity. The identity \(T_G(Q_dYQ_d)=q_d^2 T_G(Y)\) holds exactly. The same supremum estimate as in the direct proof now enforces every cap at once. The common denominator degree is at most \(5N\), comprising \(2N\) from the cardinals, at most \(N\) linear factors from the local tangent disks and \(2N\) from the two attenuators. This counts scalar denominator degree, not minimal state dimension. Existence of real-valued feasible jets does not by itself prove existence of rational-valued jets when equality constraints have irrational coefficients.

## When a nonzero value at infinity is permitted

One may first retain an optional common real internal reducing subspace \(E\subset\ker P\), on which every sample acts as the same real symmetric orthogonal \(U\). On its orthogonal complement require the strict compressed-speed condition. Test all loaded values and derivatives on the **full** matrix \(U\oplus Y\), with zero derivative on \(E\). Omitting \(U\) from the feedback calculation would be wrong if a load mixes the subspaces. Apply the construction only to the complement and reattach \(U\) before attenuation. Empty \(E\) is permitted.

To see necessity, replace any fit by \(Z=Q_d X Q_d\) for one \(d>0\). This preserves all samples and inequalities. Its constant lossless directions form a subspace \(E\) invariant under conjugation by reality. Equivalently, on any fixed interior point they form the kernel of the passivity defect, since equality at an interior point forces constant action by the scalar maximum principle. At positive real \(s\), \(Z(s)\) is real symmetric. Consequently the lossless directions are the eigenspaces of eigenvalues \(+1,-1\) there. This yields a real symmetric orthogonal restriction \(U\) and a reducing subspace because the action is constant and the matrices are symmetric. Since \(|q_d(s)|<1\) at positive real \(s\), equality through both attenuators forces both the constant input and its output to have no external component. Thus \(E\) is internal. The null-speed argument now forces strict speed on the complement at every node. In particular any perfectly lossless constant part of a candidate with external energy need not be kept.

## One scalar termination as a corollary

When \(D=c\) is scalar and \(|c_j|<1\), take \(H_j=-(PX_j+X_jP)\). Its compressed speed is the compression of \(P+X_j^*PX_j\). A null vector there would be a unit internal input carried to a unit internal output, impossible for \(|c_j|<1\). The loaded tangent is a phase change on the boundary. When \(|c_j|=1\), the couplings vanish. Take \(H_j=-X_j\). Its compressed speed is the identity and the loaded first variation is again purely a phase change, because the coupling product has zero derivative. Both choices preserve symmetry and conjugation. This proves the finite-cap assertion even for several external ports, provided that there is a single fixed terminated coordinate.

The [diagonal-load obstruction](OBSTRUCTION.md) demonstrates why pointwise feasibility alone cannot replace the speed and active-derivative checks. The [switched-port example](OBSTRUCTION.md) shows why the fixed observation condition cannot simply be dropped.
