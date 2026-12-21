# Two limits on simultaneous passive interpolation

Fix the right half-plane convention. A fit is real rational, analytic on the closed half-plane and contractive there in spectral norm. A reciprocal fit is symmetric under transpose. All the caps below are constant and hold on the entire imaginary axis. Both failures occur already at \(s=i\) and its conjugate. They persist if a zero at infinity is prescribed. Every displayed sample is itself a contraction, and all terminating loads have norm below one.

## The boundary fact

If a scalar rational Schur function \(f\) has \(|f(i)|=1\) and \(f'(i)=0\), it is constant. Otherwise the first nonzero Taylor term of \(f(s)/f(i)-1\) at \(i\) has degree at least two. Along some ray into the half-plane that term has positive real part, violating contractivity. This is the elementary analytic-boundary case of a standard angular derivative phenomenon. For background see [Agler and Young's treatment of boundary interpolation](https://arxiv.org/abs/0905.4759).

Below, primes mean differentiation along \(s=i\omega\) at \(\omega=1\). Zero tangential derivative implies zero complex derivative. For a real unit vector \(v\), \(f(s)=v^T X(s)v\) is scalar Schur. If \(f(i)=i\), then \(\operatorname{Im} f'=0\) by local maximality of \(|f|\). Enforcing \(\operatorname{Re} f'=0\) as well is impossible because the conjugate sample has \(f(-i)=-i\).

## One observed port and two separately terminated ports

Take
\[
 X(i)=\frac12\begin{pmatrix}
 0&1&1\\
 1&i&-i\\
 1&-i&i
 \end{pmatrix},\qquad X(-i)=\overline{X(i)}.
\]
The three eigenvalues of \(X(i)^*X(i)\) are \(1/2,1/2,1\), in the basis of the first, sum and difference channels. The difference vector \(v=(0,1,-1)^T/\sqrt2\) obeys \(X(i)v=i v\).

Partition the scattering matrix into the observed scalar \(a\), row \(B\), column \(C\) and internal block \(D\). For a diagonal load \(G\), the internal incident wave is \(t=G(C+Dt)\), and \(\Gamma=a+Bt\). Because \(G\) is strictly contractive, the inverse in that equation exists. At the symmetric sample,
\[
 \Gamma'=q^T X' q,\qquad q=(1,t^T)^T .
\]
Indeed \(t'=(I-GD)^{-1}G(C'+D't)\) and \(B(I-GD)^{-1}G=t^T\). The transpose has no conjugation, and the formula does not require the hypothetical derivative to be symmetric.

Impose the single common cap \(5/26\) for six diagonal loads. In each row use \(\epsilon=1,-1\). Write \(h_\epsilon=(60\epsilon+25i)/169\).

| Diagonal of G | t | Loaded value at i | Weight w |
|---|---|---|---:|
| \((5\epsilon/13,5\epsilon/13)\) | \((5\epsilon/26,5\epsilon/26)\) | \(5\epsilon/26\) | \(-312\epsilon\) |
| \((5\epsilon/6,0)\) | \((h_\epsilon,0)\) | \(h_\epsilon/2\) | \(169\epsilon\) |
| \((0,5\epsilon/6)\) | \((0,h_\epsilon)\) | \(h_\epsilon/2\) | \(169\epsilon\) |

All six attain the cap exactly at the sample. Each must satisfy \(\operatorname{Re}(\overline{\Gamma}\Gamma')=0\). Substituting the table gives the real matrix identity
\[
 \sum_G w_G\,\overline{\Gamma_G}\,q_G q_G^T
   = \frac{1500}{169} vv^T.
\]
Contract this identity entrywise against \(X'\) and take real parts. The left side vanishes and the right side is \(1500\,\operatorname{Re}f'/169\). The boundary fact proves impossibility. This failure survives dropping reciprocity of the fitted function. All six loads are real diagonal constants with independent port terminations.

## Two ports when the observed side can switch

For a reciprocal two-port \(X=\left(\begin{smallmatrix}a&b\\b&c\end{smallmatrix}\right)\), prescribe \(X(i)=i\mathbf1\mathbf1^T/2\), \(\mathbf1=(1,1)^T\), and the conjugate sample. The plus direction \(v=\mathbf1/\sqrt2\) is lossless with \(X(i)v=i v\). The other singular value is zero.

Impose caps in **both** observation directions for each of the following real loads.

| g | 0 | 7/12 | 9/20 |
|---|---:|---:|---:|
| Cap | 1/2 | 12/25 | 20/41 |

Let \(d=ac-b^2\). The forward response is \((a-gd)/(1-gc)\) and the reverse response exchanges \(a,c\). Both have magnitude \(1/\sqrt{4+g^2}\) at the samples, exactly the caps above. Stationarity at zero load implies \(\operatorname{Im}a'=\operatorname{Im}c'=0\). Differentiating the squared magnitudes at either nonzero load then gives
\[
 (1+g^2/4)\operatorname{Im}d'
  =\tfrac12\operatorname{Re}c'
  =\tfrac12\operatorname{Re}a'.
\]
Their distinct squared loads force all three terms to vanish. Since \(d'=i(a'+c'-2b')/2\), also \(\operatorname{Re} b'=0\). Thus \(\operatorname{Re} f'=0\), again impossible. The fixed-direction condition in the two-port theorem is essential.

## Replay

Run `python -B -S obstructions.py` with Python 3.10 or later. The program performs exact Gaussian-rational arithmetic, checks the sample values and certifies the three-port identity on all 18 real jet coordinates. For the switched case it separately checks by rational elimination that the six stationarity equations force the lossless real-part derivative to vanish. The human boundary argument completes the proof. Neither example asserts that any individual load alone is inconsistent.
