# Can a passive fit meet a return-loss mask?

Consider a reciprocal two-port described using equal real reference impedances at both ports. Fix a frequency-independent real load reflection coefficient \(-1<g<1\). A fitted scattering matrix \(X(s)\) must be real-rational, proper, symmetric under ordinary transpose, analytic on the closed right half-plane including infinity, and contractive there in operator norm. We use \(\omega\) for angular frequency and \(s=i\omega\) on the measurement axis. Put

\[
 \Gamma_g(X)=X_{11}+\frac{gX_{12}X_{21}}{1-gX_{22}}.
\]

For a constant \(0<\tau<1\), passing means \(|\Gamma_g|\le\tau\). For 10 dB minimum return loss, \(\tau^2=1/10\). Only the sampled errors are constrained. A desired time response, topology, propagation delay, prescribed low order or bounds on the error between samples are additional requirements.

## Decision and limitation

**Theorem.** Suppose a finite list of samples at distinct positive frequencies prescribes allowed sets of matrices, with optional constraints at DC or infinity. An admissible rational fit satisfying the mask at **all frequencies** exists exactly when every sample set contains a symmetric contraction satisfying the mask at its own frequency. At DC and infinity the selected matrices must also be real. Treat duplicate measurements as simultaneous constraints at the same frequency. Conjugate negative-frequency data before combining them with the positive-frequency data.

If infinity is free, the fit may be strictly proper. With this choice the constructed fit is strictly contractive and strictly below the reflection limit at every unprescribed finite frequency. Let \(N\) count all distinct interpolation nodes after including the negative-frequency conjugates, any specified DC, and an infinity node. The construction has scalar common denominator degree and McMillan degree at most \(4(N-1)\) after returning to the original port references.

**The converse warning.** If the sample sets admit even one passive fit with no mask required, then for every chosen untested positive frequency there is a passive fit consistent with those same sets and **violating** the mask there. This is true even if the measured samples are exact and all of them pass. Insert the additional value \(\operatorname{diag}(r,0)\), with \(\tau<r<1\), and its conjugate, and apply the construction below with limit one. If the original samples passed, both fits can take precisely the same values at every original sample. The theorem characterizes possible models. It cannot certify what a device does between measured frequencies.

### Weighted backward error

At sample \(j\), let \(S_j\) be the tabulated complex matrix, allowed to violate reciprocity or passivity. Let \(w_j>0\) be a fit weight in linear amplitude units. Define \(d_j\) as the smallest \(\|B-S_j\|_2/w_j\) over symmetric contractions \(B\) meeting the loaded mask. Take the real subclass at DC and infinity. At duplicated or conjugate observations use the maximum weighted residual inside the local minimization. The minimum exists by compactness, with \(B=0\) available. Then

\[
  \min_{\substack{X\ {\rm admissible}\\|\Gamma_g(X(i\omega))|\le\tau\ \forall\omega}}
     \max_j \frac{\|X(i\omega_j)-S_j\|_2}{w_j}
     =\max_j d_j.
\]

Restriction to the samples gives one inequality. Interpolation of independently chosen minimizers gives the reverse. If strict properness is required at a prescribed infinity sample, use the additional constraint \(B=0\) there.

A single rigorous lower bound on \(d_j\) above the allowed tolerance rules out every such fit, including lower-order fits and those subject to further physical restrictions. The positive direction only guarantees existence in the stated unrestricted class. If the samples are already contractive, reciprocal and passing, a fit exists even at zero sampled error. This fact alone is weak evidence of a good macromodel.

## Step 1. Make the loaded return a coordinate

Write \(G=\operatorname{diag}(0,g)\), \(D=\operatorname{diag}(1,\sqrt{1-g^2})\). Use

\[
 Y=-G+D X(I-GX)^{-1} D,\qquad
 X=G+D Y(I+GY)^{-1}D .
\]

These are inverse transformations between symmetric contraction balls. To verify the first, let the old incident and outgoing waves be \(a,b\), the new ones \(u,v\). Set
\[
  b=Xa,\qquad
  \begin{bmatrix}v\\a\end{bmatrix}=
  \begin{bmatrix}-G&D\\D&G\end{bmatrix}
  \begin{bmatrix}u\\b\end{bmatrix}.
\]
The block matrix is a self-adjoint unitary. Solving gives \(v=Yu\), and energy balance gives
\(\|u\|^2-\|v\|^2=\|a\|^2-\|b\|^2\).
The old incident vector \(a=(I-GX)^{-1}Du\) is nonzero for \(u\ne0\). Thus strict contractivity is preserved too. The inverse follows by replacing \(g\) with \(-g\), or solving the block equations. The push-through identity \(X(I-GX)^{-1}=(I-XG)^{-1}X\) preserves transpose symmetry. All denominators are invertible since \(|g|<1\). These maps respect conjugation because \(g\) is real.

For \(u=e_1\) the old waves satisfy \(a_1=1\) and \(a_2=g b_2\). Thus \(Y_{11}=\Gamma_g(X)\). Each selected sample \(Y_j\) now obeys the two balanced convex constraints \(\|Y_j\|_2\le1\) and \(|(Y_j)_{11}|\le\tau\). If the infinity node is free set \(X_\infty=0\), equivalently \(Y_\infty=-G\).

**Why the change of coordinates matters.** For \(g=1/3\), the two real symmetric contractions
\[
 X_\pm=\begin{bmatrix}-2/5&\pm4/5\\ \pm4/5&2/5\end{bmatrix}
\]
both have \(\Gamma_g=-2/13\), inside the 10 dB mask. Their arithmetic mean has \(\Gamma_g=-2/5\), outside it. Thus convex interpolation of the original matrices can lose the loaded mask. In the changed coordinates the mask constrains a single linear entry. A second load generally constrains a different nonlinear expression.

## Step 2. Interpolate by explicit stable rational functions

There are \(m=N-1\) finite nodes \(\omega_j\), symmetric under sign change. Choose arbitrary positive real scales \(c_j\) equal on opposite nodes. Use a complex frequency variable \(x=-is\), real on the measurement axis. Define real polynomials

\[
 P(x)=\prod_j (x-\omega_j),\qquad P_j(x)=P(x)/(x-\omega_j),\qquad
 Q(x)=P(x)^2+\sum_j c_j^2 P_j(x)^2.
\]

The polynomial \(Q\) is even, monic of degree \(2m\), and strictly positive on the real axis. At each finite node its own summand is nonzero. Elsewhere \(P\ne0\). Factor it as \(Q=H H^\#\), where \(H\) is monic with precisely the \(m\) upper-half-plane roots including multiplicity, and \(H^\#(x)=\overline{H(\bar x)}\). This factorization exists by conjugate pairing. Since \(Q\) is even, the roots of \(H\) are preserved by \(x\mapsto-\bar x\), so \(H(-\bar x)=(-1)^m\overline{H(x)}\).

Define
\[
 B(x)=H^\#(x)/H(x),\qquad
 \phi_\infty(x)=P(x)^2/H(x)^2,\qquad
 \phi_j(x)=\frac{c_j^2P_j(x)^2}{B(\omega_j)\,H(x)^2}.
\]
On the real line \(B\) has unit modulus, with \(B(\infty)=1\). Equivalently \(\phi_j=(B/B(\omega_j))\,w_j^\circ\), where

\[
 w_j^\circ(x)=
 \frac{c_j^2/(x-\omega_j)^2}{1+\sum_k c_k^2/(x-\omega_k)^2},\qquad
 w_\infty^\circ(x)=
 \frac{1}{1+\sum_k c_k^2/(x-\omega_k)^2}.
\]

The circle denotes interpolation weights, unrelated to fit-error weights. At each node use the continuous limiting values. Each cardinal function equals one at its own node and vanishes at all others. For every real \(x\), including infinity,

\[
   \sum_{\nu}|\phi_\nu(x)|=1,\qquad
   \phi_{-\nu}(-\bar x)=\overline{\phi_\nu(x)}
\]
where the conjugation identity treats zero and infinity as their own partners.

Now put \(Y(s)=\sum_\nu\phi_\nu(-is)Y_\nu\). It is proper, with poles only at \(s=i\xi\) for upper-half-plane roots \(\xi\), all strictly in the open left half-plane. Conjugate nodes and values make \(Y(\bar s)=\overline{Y(s)}\). Ordinary symmetry follows term by term. Taking absolute values proves \(\|Y(i\omega)\|_2\le1\) and \(|Y_{11}(i\omega)|\le\tau\). If \(Y_\infty=-G\), its weight is positive at all unprescribed finite frequencies, so both inequalities are strict there. The same weak bounds hold throughout the closed right half-plane by applying the scalar maximum principle to \(u^*Y(s)v\) for all unit vectors and to \(Y_{11}(s)\), including the continuous value at infinity via a half-plane to disk change of variables.

## Step 3. Undo the reference change and count states

The inverse in Step 1 is analytic throughout the same closed half-plane, including infinity, since \(\|GY(s)\|_2\le |g|<1\). It preserves the sampled values and returns a real-rational symmetric contractive model with the asserted loaded response. When \(Y_\infty=-G\) it gives \(X_\infty=0\). This proves the feasibility equivalence. The necessity direction follows immediately by sampling.

Write \(Y=A/d\) with real polynomial matrix \(A\) and scalar denominator \(d\) of degree \(k\le2m\), the degrees of the numerators at most \(k\). One may take \(d=(-1)^m H(-is)^2\) by the root symmetry. The inverse has entries

\[
 X_{11}=\frac{A_{11}(d+gA_{22})-g A_{12}^{\,2}}{d(d+gA_{22})},\qquad
 X_{12}=\frac{\sqrt{1-g^2}\, A_{12}}{d+g A_{22}},\qquad
 X_{22}=\frac{A_{22}+g d}{d+g A_{22}} .
\]

Thus a common denominator of degree at most \(2k\) suffices. For the state bound, implement \(Y\) with two scalar input companion chains of length \(k\), one per input, followed by linear combinations to produce the two outputs and a constant feedthrough. Such a realization uses at most \(2k\) real states. The inverse transformation is static feedback around this realization. The internal equations have a unique algebraic solution since \(I+G Y_\infty\) is invertible. Substitution changes the state and output matrices without adding states, so the McMillan degree is at most \(2k\le4m\). No minimality of this model order is claimed.

### A limited sharpness property

For arbitrary independent complex scalar data \(|y_j|\le1\), a universal complex-linear rational interpolation rule \(\sum_\nu\psi_\nu y_\nu\) preserving the unit bound must satisfy \(\sum_\nu|\psi_\nu|\le1\) pointwise on the boundary, by choosing the phases of the data. At another node \(\nu\ne j\), \(|\psi_\nu|=1\) has a differentiable local maximum, so \(1-|\psi_\nu|=O(t^2)\) in a real local boundary coordinate. Hence \(\psi_j\) vanishes to order at least two there. This also applies at infinity in the local coordinate \(1/x\). A nonzero rational function therefore needs degree at least \(2(N-1)\) to supply those zeros. The scalar functions above attain this count. This lower bound concerns fixed complex-linear kernels for independent data. It does not impose a lower bound on data-dependent Schur interpolation, on rules restricted to conjugate pairs, or on an individual fit.

## Corollary for passbands and out-of-band samples

Keep **one fixed real load** \(g\) for the entire problem. Allow a finite family of closed bands \(\Omega_b\) in real frequency, each requiring \(|\Gamma_g|\le\tau_b\) for \(0<\tau_b<1\). Mirror each positive-frequency band about zero. The bands may overlap. Require the local mask at each measured frequency only for the bands containing that frequency, using the tightest applicable cap. Other records may have large reflection. Take infinity free, and set \(X_\infty=0\).

The theorem and weighted-error equality still hold with these local conditions and the corresponding continuous passband requirements. For the proof let \(d_{jb}=\operatorname{dist}(\omega_j,\Omega_b)>0\) when a finite node is outside a band. Choose positive scales, equal on opposite nodes, sufficiently small that for each band

\[
 (1-\tau_b)\sum_{j:\omega_j\notin\Omega_b}
       \frac{c_j^2}{d_{jb}^2}<\tau_b .
\]

This is possible since the list is finite. At any frequency in that band other than an interpolation node, the total weight of the outside nodes is at most \(w_\infty^\circ\) times the sum in the display. The infinity response has zero first entry. Therefore

\[
 |Y_{11}|\le\tau_b(1-w_\infty^\circ)
       +(1-\tau_b)\sum_{j:\omega_j\notin\Omega_b}w_j^\circ
       <\tau_b .
\]

At a node the prescribed value supplies the required inequality. The same degree bound holds. If the infinity response is prescribed and already satisfies every cap strictly, replace the right side of the scale condition by \(\tau_b-|(Y_\infty)_{11}|\). A band with limit exactly zero is excluded because vanishing on an interval forces a rational entry to vanish identically. Changing the real load from one band to another also falls outside this corollary. One common reference change is used throughout.

**The price of sharply localized weights.** Let one scale tend to zero while the others remain bounded. Near its finite node \(x_0\) the pair of nearby roots of \(Q\) satisfies

\[
 (x-x_0)^2\left[1+\sum_{j\ne0}\frac{c_j^2}{(x-\omega_j)^2}\right]+c_0^2=0.
\]

Here the subscript zero labels the chosen node. If the other scales are fixed, substitute \(x=x_0+c_0 z\). At \(c_0=0\) the two simple solutions are \(z=\pm i/\sqrt{1+\sum_{j\ne0} c_j^2/(x_0-\omega_j)^2}\). The implicit function theorem gives a pair approaching the real axis at linear speed. The same argument applies when a conjugate partner shrinks at the same rate. The upper root creates a potential pole of the interpolation kernels within \(O(c_0)\) of the imaginary axis after \(s=i x\). A narrow feature or slow decay can result. A particular fitted matrix may cancel poles, and the inverse port transformation can move poles. No lower bound on the decay time of every feasible fit follows. The worked example gives an explicit mode, without relying on general pole persistence.

## Evaluation on the measurement axis

The factor \(B(x)\) can be evaluated as the product of \((x-\bar\xi)/(x-\xi)\) over the roots \(\xi\) of \(H\), each factor of unit modulus. Normalize the list \(1,c_j/|x-\omega_j|\) by its maximum before squaring and summing. At an exact node return the prescribed value directly. This avoids direct high-degree polynomial evaluation. When \(Q\) has repeated or nearly colliding roots, finding them numerically is a separate conditioning problem. An approximate root list by itself is insufficient to certify an exact interpolant. The accompanying example uses a proved factorization and requires no numerical root recovery.

## What changes the answer

A fixed load independent of frequency is essential to this construction. It makes both port-reference transformations constant, real and lossless. Several loads with simultaneous masks, a complex reactive matching network, unknown reference planes, a prescribed rational order, network topology, tolerances throughout an interval or bounds on impulse duration require further work. A fitted matrix satisfying this theorem need not resemble a given physical device away from the table. The construction can insert narrow features of no engineering interest. Treat the negative direction as an obstruction to constrained fitting, and the positive direction as a feasibility benchmark.
