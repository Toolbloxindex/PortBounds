# Can several return-loss requirements be met by a single passive fit?

A manufacturer may want one reciprocal model to satisfy a mask for every termination in a list. A different model for each termination does not answer that question. Here the loads can appear in the **same test at the same frequency**.

**For one terminated port and one observation side, the answer is pointwise.** At each tabulated frequency, find one symmetric contraction that meets the sample tolerances and every applicable loaded mask at once. If that is possible at every sample, some passive, stable, real-rational model meets the masks on the entire collection of specified bands. The cost of the construction is at most $5N$ in common denominator degree for $N$ signed interpolation nodes including infinity. It can require very slow decay.

**Two terminated ports change the answer.** The [six-load example](review/OBSTRUCTION.md) has feasible sample values under six ordinary diagonal loads. No reciprocal real-rational passive interpolant of any order can obey the same six masks at all frequencies. The obstruction is a boundary derivative, even though no derivative data were requested.

This note gives a construction, then a necessary and sufficient finite test that restores the missing derivative condition in arbitrary dimension. It does not impose a target order, topology, group delay, or minimum distance from the imaginary axis. In particular it says very little about fidelity between sampling frequencies. A [pair of explicit fits through identical data](../FieldFit/EXAMPLES.md) illustrates the risk.

## Model and conventions

Use real reference impedances and power waves. Let $s$ be complex frequency. A model $X$ is symmetric under ordinary transpose, real-rational, analytic on the closed right half-plane including infinity, and has spectral norm at most one there. At $s=i\omega$ partition the response into $p$ external and $r$ terminated ports,

$$
X=\begin{pmatrix}A&B\\B^T&C\end{pmatrix},
\qquad \Gamma_G(X)=A+B(I-GC)^{-1}G B^T .
$$

Indeed $a_{\rm int}=G b_{\rm int}$, where $a,b$ are incident and outgoing waves. Use constant strict contractions $G$, so every inverse exists. For a two-port $p=r=1$ the response is $a+gb^2/(1-gc)$. Use the same external block for all masks. A target of 10 dB return loss for a scalar response is $|\Gamma|^2\le 1/10$.

We ask for a finite collection of limits on closed frequency intervals, which may coincide or overlap. Each limit has the form

$$
|\ell(\Gamma_G(X))|\le \tau,\qquad \tau>0
$$

for a fixed complex linear functional $\ell$, such as one entry. Intervals live on the imaginary axis completed by infinity. A semi-infinite interval includes its endpoint at infinity. Constraints at negative frequencies must be the conjugates of the corresponding positive-frequency constraints. One can add these constraints explicitly. For a complex load this conjugates the load as well. Constant non-real terminations are frequency-domain tests. We make no claim that such loads by themselves describe real causal devices.

A **node** is a distinct sample on this extended axis. Combine all requirements at a repeated node. Add the conjugates of all finite nonzero nodes. Include infinity, with prescribed value zero for a strictly proper fit. For a general proper fit with free infinity one may choose its value. At DC and infinity the value must be real. Thus $N=m+1$ for $m$ finite nodes. Other than these rules, each node may have its own set of permitted matrices. The results are conditional on finding simultaneous witnesses in those sets.

### Theorem 1. One terminated port

For $r=1$, a fit exists if and only if every node has a compatible symmetric contraction satisfying the masks active there. The same choice must serve every load at that node. Conjugate pairs must use conjugate choices. For free infinity the fit can be strictly proper. A common denominator of degree at most $5N$ suffices. For rational real and imaginary parts of the chosen matrices, rational frequencies and real-rational symmetry, all polynomial coefficients can be rational.

In the two-port scalar case the result also holds for arbitrary collections of $|g|<1$ on a **fixed finite family of closed bands**, with positive caps having a common positive lower bound. The family of bands matters. A positive cap that falls linearly on both sides of a saturated sample can admit no differentiable fit.

**Weighted accuracy.** With positive weights $w_j$, the smallest possible maximum sampled error $\max_j\|X_j-S_j\|_2/w_j$ is the maximum of the separate minima at the distinct nodes, with all simultaneous requirements imposed locally. In the case of duplicate or conjugate observations, minimize the largest normalized error within the combined set. Compactness gives attainment for closed constraints. This is a feasibility statement. The local simultaneous problems may be nonconvex. Running a single-load optimizer separately for each load does not generally solve them.

## 1. A rational partition of boundary values

Normalize frequencies by any fixed positive frequency. Write $a_j=i\omega_j$ and

$$
F(s)=s+\sum_{j=1}^m (s-a_j)^{-1},\qquad
r_j=a_j+\sum_{k\ne j}(a_j-a_k)^{-1}.
$$

$F$ has positive real part in the open right half-plane and is purely imaginary on the boundary away from the nodes. Its regular term at $a_j$ is the purely imaginary $r_j$. Put

$$
N_j=(s-a_j)^{-2}+2r_j(s-a_j)^{-1},\qquad
N_\infty=s^2,\qquad
\phi_j=\frac{N_j}{(M+F)^2}.
$$

The symbol $\phi_j$ includes the infinity node. Take $M>0$ with $M^2>2m+2\sum |r_j|^2=:J$. The key facts are

1. $\sum N_j=F^2-2m$, by matching the principal parts at every pole and the polynomial part at infinity.
2. On the imaginary axis, write $F=if$. The $N_j$ are real. Completing a square gives $N_j\le |r_j|^2$ for finite nodes, and $N_\infty\le0$. Hence
$$
 \sum|\phi_j|\le\frac{f^2+J}{f^2+M^2}
 =1-\frac{M^2-J}{f^2+M^2}.
$$
3. Use the local variable $t=s-a_j$ at a finite node and $t=1/s$ at infinity. At its own node each function equals $1-2Mt+O(t^2)$. At every other node it is $O(t^2)$. Thus it interpolates the values and has a common first derivative in these local coordinates.
4. The apparent poles at the nodes are removable. Multiplication by $P^2$, $P=\prod(s-a_j)$, gives common denominator $[(M+F)P]^2$ of degree $2N$, with no root in the closed right half-plane. Conjugate nodes give conjugate functions.

An auxiliary scalar for $d>0$ is

$$
 q_d=\frac{F}{d+F},\qquad
 |q_d(i\omega)|^2=\frac{f^2}{d^2+f^2}.
$$

It is stable with degree at most $N$, takes the value one at **all** nodes and has local expansion $1-dt+O(t^2)$. The quantity $|f|$ is of order $1/|t|$ near any node on the boundary.

## 2. A direct proof for one terminated port

First construct a symmetric rational core $Y$ from the tabulated blocks $(A_j,b_j,c_j)$. Use the common corrected cardinals

$$
 \psi_j=\phi_j\left(1+\frac{2M}{K+F}\right)
$$

with $K>0$ so large that $(1+2M/K)|c_j|<1$ whenever $|c_j|<1$. These functions have the prescribed cardinal values and zero derivative at every node. Interpolate $A,b$ with $\psi_j$. For $c$ use $\psi_j$ at the nodes with $|c_j|<1$ and the original $\phi_j$ for $|c_j|=1$. The sum-of-moduli bound now gives $|c|<1$ off the nodes, with a quadratic gap near every lossless contact. The core is proper with common denominator degree at most $3N$.

For a complex symmetric matrix the norm is the maximum absolute value of its quadratic form over complex unit vectors, by the Takagi factorization. Equivalently require the real part of that form to be at most the squared vector norm, since a global phase is free. For an external unit vector $v$ and scalar internal coordinate $z$, maximize

$$
 \operatorname{Re}(v^T A v+2z b^T v+c z^2)-|z|^2.
$$

Solving this real two-variable quadratic when $|c|<1$, then varying the phase of $v$, gives the following cost. The core is contractive exactly when $L\le1$,

$$
 L=\sup_{\|v\|=1}\left(
 \left|v^T A v+\frac{\bar c (b^T v)^2}{1-|c|^2}\right|
 +\frac{|b^T v|^2}{1-|c|^2}\right).
$$

For instance, with $p=1$ this is the farthest modulus in the loaded disk as the termination ranges over the open unit disk. At a node with $|c_j|=1$, passivity forces $b_j=0$ and $A_j$ is contractive. Off that node $b=O(t^2)$ and $1-|c|^2$ has a positive quadratic lower bound. Thus $L\le 1+O(|t|^2)$ there. The same inequality holds near interior $c_j$ by the vanishing first derivatives and the node constraint.

The change in any active loaded response is also $O(|t|^2)$ near its node. At a lossless contact this follows from $\|b\|^2/(1-|c|)=O(|t|^2)$, uniformly for $|g|<1$. At interior data it follows from the same formulas with uniformly bounded denominators. A closed band missing a node stays away from it. These bounds extend to the stated scalar families by the uniform floor on the caps.

Now set $D_d=\operatorname{diag}(q_d I_p,1)$ and $X=D_d Y D_d$. At a boundary frequency this multiplies $L$ and the magnitude of every loaded response by $|q_d|^2$. Let $R$ be the maximum of zero, $L$, and all applicable normalized response magnitudes. Near each node $R\le1+O(|t|^2)$, and away from the nodes it is bounded. Consequently

$$
 d^2>\sup_{\omega\ \mathrm{off\ nodes}} f(\omega)^2\,[R(\omega)-1]_+
$$

is possible, and ensures both contraction and the masks everywhere. Here $[u]_+=\max(u,0)$. At the nodes use the interpolated values directly. Contractivity extends into the right half-plane by the maximum principle applied to scalar compressions of $X$. The extra two factors cost at most $2N$ in common denominator degree. Choosing $M,K,d$ as sufficiently large integers proves the rational coefficient statement.

The [exact worked example](review/) separates feasibility of the load masks from passivity. Both masks hold everywhere at $d=10$, yet the network has gain. For that fixed core the exact passivity threshold subject to the two masks is $d^2=102$.

## 3. A finite condition in arbitrary dimension

Here is a version for any fixed external block, any number of terminated ports, and finitely many constant loads and masks as specified in the model. A single partition into observed and terminated ports must underlie every test. The [counterexample for testing both sides](review/OBSTRUCTION.md) shows why it matters.

At a node write $X(s)=X_j+t H_j+O(t^2)$ in the local variable from Section 1. Let

$$
 \mathcal L_j=\ker(I-X_j^*X_j)
$$

be the space of lossless inputs. Call a collection of first derivatives admissible when it respects symmetry, reality and the following two conditions.

1. The compression of $-X_j^*H_j$ to $\mathcal L_j$ is Hermitian positive definite. The condition is vacuous for a strict contraction.
2. At every tight mask, the first derivative of $|\ell(\Gamma_G)|^2$ into each permitted side of its interval is nonpositive. At an interior contact it is zero. At an isolated point there is no derivative test. Use the actual side in the local coordinate, including the orientation change at infinity.

For fixed matrices these tests are linear inequalities, equalities and positive definiteness conditions on the first derivatives. In particular they are homogeneous under positive scaling at a node. To compute the derivative, put $T=(I-GC)^{-1}G$. For the variation $H=(H_A,H_B,H_C)$ the variation of $\Gamma_G$ is

$$
 H_A+H_B T B^T+B T H_B^T+B T H_C T B^T .
$$

At a finite node vary $X$ by $i H_j$ for increasing $\omega$. Use twice the real part of the resulting scalar variation times the conjugate response.

### Theorem 2. Strictly proper interpolation

Impose $X_\infty=0$. There is an admissible fit if and only if there are compatible sample matrices and admissible first derivatives. The common denominator degree bound $5N$ still holds.

**Necessity.** The derivative condition at a tight mask is calculus. On $\mathcal L_j$, contractivity along both imaginary directions forces the compression of $X_j^*H_j$ to be Hermitian. Contractivity in the inward real direction gives the nonpositive sign. To see strictness, for a lossless unit vector $v$ consider the scalar function $h=(X_jv)^* X(s)v$. It is a Schur function with value one at the contact. If its derivative vanishes, either it is constant or its first nonzero Taylor term has order $k\ge2$. The latter is impossible. Some ray inside the half-plane makes the real part of that term positive. In the constant case equality in Cauchy–Schwarz gives $X(s)v=X_jv$ everywhere, contradicting $X_\infty=0$.

**Sufficiency.** Choose the rational cardinals from Section 1. Independently at each node, scale $H_j$ by $\lambda_j>0$ large enough that

$$
 D_j=\lambda_j H_j+2M X_j
$$

still has strictly positive inward speed on the lossless space. Use equal scales on conjugate pairs. We claim the affine matrix $X_j+uD_j$ is a contraction on a sufficiently small disk tangent to the imaginary axis at zero,

$$
 \operatorname{Re}u\ge K_j|u|^2 .
$$

Indeed the defect of this matrix is
$$
 I-X_j^*X_j-u X_j^*D_j-\bar u D_j^*X_j-|u|^2D_j^*D_j .
$$

Write the defect on $\mathcal L_j$ and its orthogonal complement. On the complement the constant term has a positive gap, preserved for small $|u|$. The off-diagonal blocks are $O(|u|)$. The upper block is bounded below by $2\eta\operatorname{Re}u\,I-O(|u|^2)I$ for some $\eta>0$. The Schur complement subtracts at most $O(|u|^2)I$. Since the disk has $|u|\le1/K_j$, increasing $K_j$ proves the claim. An absent complement or absent lossless space needs only its single remaining block.

Put $u_j=t/(1+K_j t)$ in each local coordinate. It maps the right half-plane to that disk. At the infinity node it equals $1/(s+K_j)$. Use conjugate-paired choices of $K_j$. Form the core

$$
 Y(s)=\sum_j \phi_j(s)\,\big(X_j+u_j(s)D_j\big).
$$

The boundary sum-of-moduli estimate proves passivity. The values are $X_j$. Each derivative is precisely $\lambda_j H_j$, since the cardinal's linear term cancels the added $2M X_j$. This step explains why arbitrary positive rescaling was useful. It leaves the directional inequalities unchanged. The core is symmetric, real-rational and stable. Its common denominator degree is at most $2N+N$.

The loaded responses are analytic near each boundary frequency since the loads are strict contractions. At a tight mask the derivative along any active side is nonpositive, so on that side the normalized magnitude is at most $1+O(|t|^2)$. Inactive masks are either slack or have bands disjoint from a neighborhood of the node. Apply the attenuation of Section 2 with $D_d=\operatorname{diag}(q_d I_p,I_r)$, using only the normalized active magnitudes in $R$. This preserves passivity, the sample values and strict properness. Every tested magnitude scales by the same $|q_d|^2$. The required fit follows.

### Theorem 3. Proper interpolation with lossless constants

If a nonzero feedthrough is allowed, include a real matrix at infinity. In the criterion of Theorem 2 allow one additional choice. Split off a common **real subspace of the terminated ports** on which the model is a fixed real symmetric orthogonal matrix. All node values must reduce this subspace and have the same action on it. The derivatives vanish on it and have no cross blocks to it. Require the strict derivative condition only on the remaining lossless space. Evaluate masks and their derivatives on the full matrices. The zero subspace is always an option.

**Sufficiency.** Keep the constant block unchanged and apply the core construction to the complement. The full matrix stays passive. Apply external damping as before. No simultaneous diagonalization of the loads is needed.

**Necessity.** Start with any feasible fit. Multiply on both sides by $D_d$ for any $d>0$. Every constraint remains true and all node values stay fixed. For a lossless input $v$ the inward speed increases by

$$
 d\big(\|P v\|^2+\|P X_j v\|^2\big),
$$

where $P$ projects onto the external ports. A remaining direction of zero speed is therefore entirely internal at both input and output. The scalar argument in Theorem 2 shows that the output on this direction is a fixed vector of the same norm throughout the domain. At a positive real value of $s$ the model is a real symmetric contraction. The same norm equality at that point shows that the square of this matrix acts as the identity on the direction. At every positive real frequency the input and fixed output thus interchange. This holds separately for their real and imaginary parts, and by rational continuation for all $s$.

Take the real span of all these input and output parts over all nodes. The action is one fixed real symmetric involution there. Orthogonality and transpose symmetry imply there are no cross blocks. This is the required common reducing subspace. Removing it leaves strictly positive compression on every remaining lossless direction. The same degree bound holds since the constant part costs no poles.

## 4. Consequences and scope

- When the relevant node values are strict contractions, zero derivatives suffice. The simultaneous-load obstruction needs contact with the lossless boundary or additional requirements.
- In the one-terminated-port problem there is a constructive solution even for a lossless internal port. The corresponding coupling vanishes and one can give that isolated port an inward speed without changing any loaded first derivative.
- The criterion concerns the existence of *some* first derivatives. It does not interpolate prescribed derivative magnitudes. Scaling such data would change that different problem.
- The test imposes no constraints on behavior between samples beyond passivity and the listed masks. Positive caps, fixed port roles and closed bands allow a common attenuation. A varying cap, a moving load, a fixed lossless matching network, specified transmission, or a lower bound on bandwidth or pole damping calls for a different analysis.
- Norm limits on loaded blocks can also be handled by the same proof with a boundary compression test on each active singular subspace. The scalar functional formulation above suffices here. No claim is made about computational tractability of finding compatible node values with arbitrary tolerance sets.

### A counterexample for varying caps

At an interior sample $\omega_0>0$ require $\Gamma_0=1$, and near that frequency impose the positive cap $1-|\omega-\omega_0|/2$. Pointwise the sample passes. Yet the modulus of an analytic nonzero response is differentiable near that sample. To stay under the cap, its left derivative must be at least $1/2$ and its right derivative at most $-1/2$. No differentiable response can do both.

### Relation to existing work

The two-port loaded disk is closely related to the [tetrablock characterization](https://arxiv.org/abs/1802.09056). See also [rational interpolation into the tetrablock](https://arxiv.org/abs/2101.02306), the [boundary interpolation literature](https://www.math.wm.edu/~vladi/mem.pdf) and [boundary interpolation with prescribed degree and impedance matching](https://doi.org/10.1137/16M1085577). The proof uses classical Schur functions, boundary interpolation and elementary positive-real functions. It builds on the background collected in [the fixed-load survey](../FieldFit/ENGINEERING.md). The precise issue addressed here is simultaneous loaded inequalities on one network with a single set of measurements, including lossless contacts. No claim of publication priority is needed to use the construction or the counterexamples.
