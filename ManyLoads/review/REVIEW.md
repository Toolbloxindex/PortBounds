# Independent review of simultaneous boundary loads

**Decision.** The proposed finite-load result is sound for one observed direction with a single scalar termination, fixed loads and positive upper caps that are constant on each of finitely many closed bands. The proof does not imply a bound for an arbitrary frequency-dependent cap just because it has a positive floor. Two separately terminated ports can already fail, as can observing both ends of a two-port. [The counterexamples and exact derivative certificates](OBSTRUCTION.md) describe both failures.

The director's later criterion using compatible boundary derivatives resolves the finite-load case in any dimension under the qualifications below. This review checks the arguments, gives an exact independent example and identifies close prior work. This is a result about stable transfer matrices. It does not impose a fixed circuit topology, component tolerances, a prescribed operating delay or a low order budget.

## Precise assumptions

Use passive real-rational scattering matrices, analytic on the closed right half-plane including infinity. Reciprocity means transpose symmetry. Data consist of finitely many distinct nodes on the compactified imaginary axis. Include conjugate samples with conjugate values, and real samples at zero and infinity. Under strict properness set the sample at infinity to zero. A node shared by multiple conditions needs **one matrix satisfying all of them**. Repeated frequency observations cannot be fitted independently. For a real-rational fit apply the conjugate-reflected constraints as well. A cap at every point of a closed interval includes its endpoints.

For the reciprocal two-port \(X=\left(\begin{smallmatrix}a&b\\b&c\end{smallmatrix}\right)\), fix the observed port. A fixed terminating load \(g\) with \(|g|<1\) gives
\[
  \Gamma_g=a+\frac{g b^2}{1-gc}.
\]
Initially take finitely many loads, each with a finite collection of closed bands and strictly positive constant caps. For complex loads the conjugate-reflection rule matters. For real loads on positive frequencies it is automatic after reflection. Caps on different bands can differ. The passivity and cap conditions at the required nodes suffice, with no restriction on poles except stability.

The local geometry is essential. For example take a feasible datum \(\Gamma_0(i)=1\) with cap \(1-|\omega-1|/2\) on \([0,2]\). A differentiable passive magnitude at a unit contact has zero first derivative and cannot meet this positive cap. A zero cap on a whole nondegenerate interval forces a rational response to vanish identically, which may contradict data elsewhere. An unbounded family of varying bands can approach a knot from nearby frequencies without constraining the knot itself. Such cases are outside this result. A strictly positive frequency-varying cap is admissible in the flat-jet proof when it stays above the sample magnitude minus \(C\,\mathrm{dist}^2\) locally, with a uniform lower floor elsewhere.

## Direct scalar proof

For \(|c|<1\), varying a complex \(g\) in the unit disk makes \(g/(1-gc)\) range over the disk of center \(\bar c/(1-|c|^2)\) and radius \(1/(1-|c|^2)\). Hence
\[
 L=\sup_{|g|<1}|\Gamma_g|=
 \left|a+\frac{\bar c b^2}{1-|c|^2}\right|+\frac{|b|^2}{1-|c|^2}.
\]
A contraction implies \(L\le1\) by incident and outgoing wave balance. Conversely a complex symmetric matrix of largest singular value \(\sigma>1\) has a Takagi vector \((v,w)\) mapped to \(\sigma(\bar v,\bar w)\). Then \(v\ne0\) because \(|c|<1\). Choose \(g=w/(\sigma\bar w)\) if \(w\ne0\) and zero otherwise. The loaded gain on \(v\) equals \(\sigma\), contradicting \(L\le1\). The supremum over complex loads tests passivity even when the working loads are real. At a sample with \(|c|=1\), passivity forces \(b=0\). Do not use the singular formula there.

### Common rational cardinal functions

Let the \(m\) finite nodes be \(a_j=i\omega_j\), and set \(N=m+1\) including infinity. Use
\[
 F=s+\sum_j (s-a_j)^{-1},\quad
 r_j=a_j+\sum_{\ell\ne j}(a_j-a_\ell)^{-1},\quad
 N_j=(s-a_j)^{-2}+2r_j(s-a_j)^{-1},\quad N_\infty=s^2 .
\]
Then \(\sum N_j=F^2-2m\), including the infinity term. This follows by matching principal parts and the constant term at infinity. At \(s=i\tau\) write \(F=if\). Each finite numerator is real and equals
\[
 N_j=-(1/(\tau-\omega_j)-\operatorname{Im}r_j)^2+|r_j|^2,
\]
while \(N_\infty\le0\). Choose \(M>0\) with \(M^2>2m+2\sum|r_j|^2\), let \(\eta\) be this strict difference, and put \(\phi_j=N_j/(M+F)^2\). Thus
\[
 \sum|\phi_j|\le 1-\eta/(M^2+f^2)
\]
away from the nodes. The functions are stable because \(\operatorname{Re}F>0\) in the open right half-plane, \(F\) is purely imaginary on the regular boundary, and singularities at the prescribed nodes cancel. In the local variable \(t=s-a_j\), or \(t=1/s\) at infinity, the matching cardinal is \(1-2Mt+O(t^2)\) and all others are \(O(t^2)\). Conjugate pairs give real rational coefficients. A dummy finite zero datum is unnecessary when infinity is the only node.

Multiply the cardinal by \(1+2M/(K+F)\) to cancel its first jet. Sum the corrected cardinals against the samples for \(a,b\). Do this for \(c_j\) only when \(|c_j|<1\), leaving the unimodular cardinals unmodified. Choose \(K>0\) large enough for \(|c_j|(1+2M/K)\le1\) on the interior terms. Then
\[
 |c|\le1-\eta/(M^2+f^2)
\]
off the knots. In particular \(1-|c|\) is bounded below by a positive constant times the squared local distance at each knot. At interior samples, the core matrix is \(X_j+O(t^2)\). At a unimodular \(c_j\), \(b=O(t^2)\), so \( |b|^2/(1-|c|^2)=O(|t|^2)\). The same estimate holds for \(|g b^2/(1-gc)|\) **uniformly** over \(|g|<1\). Thus \(L\) and the loaded magnitudes exceed their sample bounds by at most \(O(|t|^2)\). Away from the knots the denominator has a uniform positive gap.

### Attenuate only the observed port

Set \(q_d=F/(d+F)\), \(d>0\), \(D=\operatorname{diag}(q_d,1)\). The final matrix \(DXD\) retains all the samples and scales every loaded magnitude and \(L\) by \(|q_d|^2=f^2/(d^2+f^2)\). If \(R\) is the maximum of \(L\) and all applicable normalized magnitudes, it suffices to take
\[
 d^2\ge\sup_{\text{regular boundary}} f^2(R-1)_+ .
\]
This is finite by the estimates at the knots, and compactness elsewhere. At a node only those closed intervals containing it can approach it from arbitrarily close nearby points. One can consequently allow infinitely many fixed strict loads on each of a **finite set of common bands** if all caps have a uniform positive floor and every knot meets every applicable cap. No distance of those scalar loads from the unit circle is needed for this boundary magnitude bound. Inside the half-plane passivity follows by the scalar maximum principle applied to each fixed pair of unit directions.

Clearing the finite node denominators shows that \(M+F,K+F,d+F\) each has a numerator of degree \(N\). The resulting common denominator has degree at most \(5N\). This is a scalar denominator bound. For the two-port scalar construction a conservative state count is \(8N\), by cascading two single-coordinate attenuators around a core of common degree \(3N\) and two input columns. Actual degrees can be lower. The parameters may be taken rational when frequencies and data have rational coordinates. Large attenuation or large jet correction can require poles very close to the boundary. Near a simple pole of \(F\) with residue one, solving \(d+F=0\) gives \(s=a_j-1/d+O(d^{-2})\). Small degree does not bound the delay or produce a broad tolerance window.

## Independent exact case

[The fixed stress specification](PLAN.md) uses \(X(0)=\left(\begin{smallmatrix}1&2\\2&1\end{smallmatrix}\right)/3\), \(X(i)=\operatorname{diag}(i/7,i)\), the conjugate sample and a zero infinity sample. The loads \(+1/2,-1/2\) have global caps \(3/5,1/7\) respectively. Both caps and passivity are tight at zero. The negative load cap and passivity are tight at \(i,-i\).

For \(M=3,K=6\) define
\[
 P=s^4+4s^2+1,\quad T=s^3+s,\quad R_k=P+kT,\quad
 U=(s^2+1)^2,\quad V=2s^3(s^2-1).
\]
Here \(F=P/T\), \(2m+2\sum |r_j|^2=7\), \(\phi_0=U/R_3^2\) and \(i(\phi_+-\phi_-)=V/R_3^2\). The explicit fit is
\[
 X_d=\frac{1}{21R_3^2 R_6 R_d^2}
 \begin{pmatrix}
  (7U+3V) R_{12} P^2 & 14 U R_{12} P R_d\\
  14 U R_{12} P R_d & (7U R_{12}+21V R_6)R_d^2
 \end{pmatrix}.
\]
For \(k>0\), the Hurwitz leading determinants of \(R_k\) are \(k,3k,2k^2,2k^2\). The denominators are stable and the endpoint identities follow by substitution.

The prespecified doubling search in [verify.py](verify.py) first succeeds at \(d=16\). The signs of the two diagonal minors, determinant and two loaded bounds were certified for every \(t=\omega^2\ge0\). In each case divide out the known contact factors at \(0,1\), substitute \(t=u/(1-u)\), and clear the denominator. The remaining Bernstein coefficients on the two halves of \([0,1]\) are strictly positive in integer arithmetic. [The original log](verify.log) also retains all failed attempts.

**After the registered search**, [sharp.py](sharp.py) determines the threshold for this fixed core. Write \(\delta=d^2\) and \(U_0=|P|^2,\ V_0=U_0+\delta |T|^2\) on the boundary. Let \(A,B,C,H\) denote numerators and denominator of the undamped core with \(H=21R_3^2R_6\), and \(W=|H|^2\). The determinant of the passivity defect multiplied by \(W^2V_0^2\) is
\[
 W^2V_0^2-W(U_0^2 |A|^2+2U_0 V_0 |B|^2+V_0^2 |C|^2)
 +U_0^2|AC-B^2|^2 .
\]
Its expansion is \(172872(\delta-102)t+O(t^2)\). Equivalently, the core equals \((1-51s^2)X(0)+O(s^3)\) at zero and \(|q_d|^2=1-\delta t+O(t^2)\). A smaller \(\delta\) is impossible. At exactly 102 the five signs are certified with just two Bernstein halves each. For larger \(\delta\) the extra port attenuation preserves feasibility. Thus 102 is sharp for this specific construction. A convenient rational fit uses \(d=11\). At \(d=10\) both load caps hold everywhere, but the determinant fails at \(t=1/2047\). See [sharp.log](sharp.log).

Run each file separately with Python 3.10+ and its standard library, for example `python -B -S verify.py`. Keep assertions enabled.

## More than one terminated port

[The tangent proof audit](TANGENCY.md) checks the finite-cap criterion, including the treatment of a constant lossless subspace. The scalar two-port proof above is independent of it.

## Prior art and scope

- The fractional transform with \(x=(a,c,ac-b^2)\) is the tetrablock function \(\Psi(g,x)\). The scalar contraction inequality is a classical tetrablock characterization. [Lykova, Young and Ajibo, Proposition 2.2](https://arxiv.org/pdf/1802.09056) cites the original work of Abouhajar, White and Young. [Related boundary interpolation into the tetrablock](https://arxiv.org/pdf/2101.02306) further studies boundary derivatives. Neither the transform nor its disk test should be claimed as new.
- [Bolotnikov and Dym](https://www.math.wm.edu/~vladi/mem.pdf) treat finite boundary interpolation with angular derivatives for matrix-valued Schur functions. [Agler and Young](https://arxiv.org/abs/0905.4759) address boundary Nevanlinna–Pick data. [Brudnyi](https://arxiv.org/abs/2106.06578) studies nonlinear peak-interpolation targets with and without boundary. Extension in a disk algebra alone gives no degree bound or analytic jets at boundary contacts.
- [Baratchart, Olivi and Seyfert](https://epubs.siam.org/doi/10.1137/16M1085577) study rational interpolation with prescribed peaks and degree motivated by impedance matching. [Stefanovski and Georgijević](https://doi.org/10.1016/j.sysconle.2016.08.009) impose frequency-region norm constraints in a bitangential control problem. [Patartics and colleagues](https://real.mtak.hu/150459/1/PatarticsEtAl_TCST22_WorstCaseUncertaintyConstructionViaMultifrequencyGainMaximizationWithApplicationToFlutterControl.pdf) use boundary interpolation to construct norm-bounded perturbations that attain several frequency responses. [A study of lossless circuits meeting two load conditions](https://ken.ieice.org/ken/paper/20260123Rcqc/eng/) illustrates the difference from an unrestricted dissipative fit.
- The narrower contribution worth further scrutiny is the combination of simultaneous loaded caps, a finite tangency criterion, bounded common degree, real reciprocity and explicit obstructions. I did not find that entire combination in this bounded search. Several sources were available only as abstracts or indexed extracts. This is no basis for a priority claim.
