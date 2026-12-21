# Simultaneous-load stress check

Locked before evaluating any case. The samples at \(s=0,i,-i,\infty\) are
\[
 X_0=\tfrac13\begin{pmatrix}1&2\\2&1\end{pmatrix},
 \quad X_i=\mathrm{diag}(i/7,i),\quad X_{-i}=\overline{X_i},\quad X_\infty=0 .
\]
Require \(\|X\|_2\le1\), \(|\Gamma_{1/2}|\le3/5\) and \(|\Gamma_{-1/2}|\le1/7\) on the entire imaginary axis. Both load caps and one singular value are tight at zero. At \(\pm i\) the second cap is tight and the lower-right entry has unit modulus. This checks both the singular-jet argument and conjugate symmetry.

Use the director's common-denominator construction with \(M=3,K=6\). Test no attenuation and \(d=1,2,4,8,\ldots\) until a simultaneous exact certificate succeeds. Sign checks must cover the entire frequency axis by exact polynomial bounds. A finite sample grid cannot establish feasibility. The first successful tested value is not a continuous minimum. No external data or numerical solver required.
