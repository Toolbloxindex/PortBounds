# Two fits through the same records, and the cost of narrow features

These are synthetic transfer functions in normalized angular frequency. They are designed to separate logical possibilities and carry no prevalence claim. The fixed real load reflection coefficient throughout is \(g=1/3\), corresponding to 100 Ω with 50 Ω port references. The 10 dB requirement is \(|\Gamma|^2\le1/10\). See [FIT.md](FIT.md) for all assumptions.

## The six original nodes

The table gives \(Y=(a,\sqrt{8/9}\,b,d)\), listing its two diagonal entries and a scaled off-diagonal entry. For each row construct the actual symmetric scattering matrix \(X\) from

\[
 X_{11}=a-\frac{g(8/9)b^2}{1+g d},\quad
 X_{12}=\frac{(8/9)b}{1+g d},\quad
 X_{22}=\frac{d+g}{1+g d}.
\]

Let \(j=i\sqrt3\). Entries at negative frequencies are conjugated.

| Normalized frequency | \(a\) | \(b\) | \(d\) | Squared reflection |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 1 | 0 |
| 1 | \((1+j)/7\) | \((4+j)/7\) | \((-1+j)/6\) | \(4/49\) |
| 3 | \((1-j)/8\) | \((-3+j)/6\) | \(1/5\) | \(1/16\) |
| Infinity | 0 | 0 | \(-1/3\) | 0 |

For frequencies 1 and 3 the squared Frobenius norm of the normalized \(Y\) is less than one. The DC row has norm exactly one. The infinity row makes \(X\) strictly proper. The four displayed rows and the two conjugate rows are all prescribed exactly, with no error tolerance.

With \(P=x(x^2-1)(x^2-9)\), choose \(c_0^2=3,\ c_{\pm1}^2=4,\ c_{\pm3}^2=12\). The polynomial from the proof in FIT.md is \(Q=(x^2+3)^5\). Thus \(H=(x-i\sqrt3)^5\) and \(B=z^5\), where \(z=(x+i\sqrt3)/(x-i\sqrt3)\). The six nodes map to the sixth roots of unity. Every normalized reflection magnitude is at most \(2/7\) by the weight bound, so the first fit meets the mask everywhere. Its McMillan degree is at most 20.

## A second fit with an unmeasured violation

On any equally spaced circle grid \(\zeta_k=\exp(2\pi i k/n)\), the cardinal functions can be written

\[
 \psi_k(z)=\left(\frac1n\sum_{\ell=0}^{n-1}(z\bar\zeta_k)^\ell\right)^2 .
\]

They are one at their own node and zero at all others, by summing a finite geometric series. On the unit circle \(\sum_k|\psi_k|=1\) by orthogonality of the Fourier matrix. Their degree is \(2(n-1)\) and their composition with \(z(x)\) has possible poles only at \(x=i\sqrt3\). For \(n=6\) these coincide with the previous kernels. The exact checker verifies the polynomial identities at eleven distinct inputs after clearing the common denominator of degree ten.

For \(n=12\) keep all original values at the even indices. At \(k=3,9\), prescribe \(X=\operatorname{diag}(1/2,0)\), equivalently \(Y=\operatorname{diag}(1/2,-1/3)\). At the other odd indices use \(X=0\). All matrices remain symmetric contractions and obey the required conjugations. This second rational fit is passive everywhere, has McMillan degree at most 44, and agrees exactly with all six original samples. At \(x=\sqrt3\), its squared reflection is \(1/4\), equivalent to about 6.02 dB. The first fit cannot exceed \(4/49\) there.

The first fit's exact value at that point is especially simple. At \(z=i\), the phase of \(\psi_k\) for the six-node fit is \(i\zeta_k\). The absolute weights of indices 1 and 2 are \((2+\sqrt3)/9\) each, and those of indices 4 and 5 are \((2-\sqrt3)/9\) each. The two entries at indices 0 and 3 vanish in the reflection sum. Multiplying the first entries by their node phases, each of the two remaining pairs sums to \(1/4-2/7=-1/28\). Thus the first reflection equals \(-i/63\). The two exact reflected power fractions at the missing frequency are **1/3969 and 1/4**.

**Reinterpret the extra row as a specified out-of-band sample.** Despite that strong reflection the second fit meets the same 10 dB mask throughout both \(|x|\le1\) and \(|x|\ge3\), with one common load. For \(x\ge0\), these passbands map to angles \(\theta\in[2\pi/3,\pi]\) and \(\theta\in[0,\pi/3]\). Their circular distances from \(i\) and \(-i\) are respectively at least \(\pi/6\) and \(\pi/2\). The geometric-sum formula bounds the combined weight of the two adverse rows by

\[
 |\psi_3|+|\psi_9|\le
 \frac1{144\sin^2(\pi/12)}+\frac1{144\sin^2(\pi/4)}
 =\frac{10+4\sqrt3}{144}<\frac18.
\]

All other first entries have modulus at most \(2/7\). The weighted upper bound throughout those closed bands is therefore

\[
 |\Gamma|\le\frac27+\left(\frac12-\frac27\right)\frac18=\frac5{16},
 \qquad
 (5/16)^2=25/256<1/10.
\]

Conjugation supplies negative frequencies. This continuum result uses the kernel inequality, independent of any plotted or numerical sampling grid. The example uses its actual kernel weights, which can certify more than the coarse sufficient scale rule in FIT.md.

## Narrow poles from small scales

A separate family has nodes \(0,\pm A,\infty\), with \(A=3\). Its scaled \(Y\) triples at those nodes are \((1/4,1/2,-1/3)\), \((3/4,0,-1/3)\) at both nonzero finite nodes, and \((0,0,-1/3)\) at infinity. The first triple has nonzero transmission. The off-band samples have reflection magnitude \(3/4\). All are strict contractions in the normalized coordinates.

Use \(P=x(x^2-A^2)\), \(c_0^2=A^2\) and \(c_{\pm A}^2=2\eta^2\) for \(0<\eta\le1/4\). Direct multiplication gives

\[
 Q=(x^2+A^2)((x^2-A^2)^2+4\eta^2 x^2),\qquad
 H=(x-iA)(x^2-2i\eta x-A^2).
\]

On \(|x|\le1\) both outside nodes have distance at least two, so their combined weight is at most \(\eta^2 w_\infty^\circ\). It follows that
\[
 |\Gamma|\le\tfrac14(1-w_\infty^\circ)+\tfrac12\eta^2 w_\infty^\circ\le\tfrac14 .
\]
This holds at DC by continuity. At either outside node the magnitude remains \(3/4\), independently of the scale.

In this example pole persistence can be checked directly. The phases at \(0,A,-A\) are \(-1,-i,i\). Thus the loaded response itself is

\[
 \Gamma(x)=
 \frac{-A^2(x^2-A^2)^2/4+6 i A\eta^2 x^3}
 {(x-iA)^2(x^2-2i\eta x-A^2)^2}.
\]

At either root \(r=\pm\sqrt{A^2-\eta^2}+i\eta\) the numerator is \(A\eta^2 r^2(A+6ir)\ne0\). These double poles appear at \(s=-\eta\pm i\sqrt{A^2-\eta^2}\). The loaded time response includes terms with a linear prefactor multiplying an exponential of decay rate \(\eta\). The decay timescale is \(1/\eta\) in normalized units. It is not a guaranteed settling time. For a physical angular-frequency unit \(\omega_0\) the timescale is \(1/(\eta\omega_0)\) seconds. At \(x=A+u\eta\) the limiting magnitude as \(\eta\) decreases to zero is \(\sqrt{u^4+36}/[8(u^2+1)]\). The transition can therefore be much narrower than a typical sampling interval. A small formal fitting residual says little about a model's decay time or behavior off grid.

## Reproduction

Run the following with Python 3.11 or later and assertions enabled. No third-party runtime, data download or root finder is required.

~~~text
python -B interpolate.py
python -B check_interpolation.py
python -B check_localization.py
~~~

The first program also accepts one or more normalized real frequencies as command-line arguments. The second checks the six-node construction exactly in \(\mathbb Q(i\sqrt3)\), compares independent formulas and probes near-node and extreme arguments in floating point. The third compares the small-scale evaluation to direct rational arithmetic at the exact binary inputs, including adjacent floating values on either side of the out-of-band sample. It checks the changes at \(A+\eta\) and \(A+2\eta\) for three scales. None of the numerical grids substitutes for the analytic continuum arguments.
