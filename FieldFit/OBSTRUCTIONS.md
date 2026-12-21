# Two synthetic rejection tests

All checks below concern one real load \(g=1/3\), an amplitude threshold \(\tau=1/\sqrt{10}\), and an absolute operator error allowance \(\delta=1/20\). Symmetric means ordinary transpose symmetry, including complex candidates. These examples were engineered to test specific implications. The margins are deliberately small. The checks are exact rational comparisons. They carry no information about how often these cases arise in a laboratory.

## 1. The raw sample passes, yet no eligible fit passes

For rational \(t\), put

\[
 C(t)=\frac{1}{1+t^2}
       \begin{bmatrix}1-t^2&2t\\2t&t^2-1\end{bmatrix}.
\]

This matrix is symmetric orthogonal. Set \(C=C(393/200)\), \(e=0.049999\), \(S=(1+e)C\). Direct evaluation puts the raw input reflection inside the mask. The source is nonpassive. The contraction \(C\) is in budget and lies outside the mask.

For any contraction \(X\) within \(\delta\) of \(S\), add \(e\) times the passivity inequality to the squared error inequality. Since \(C^*C=I\),

\[
 (1+e)(X-C)^*(X-C)\ \le\ (\delta^2-e^2)I.
\]

For \(G=\operatorname{diag}(0,g)\), the exact difference in loaded reflection of any two contractions is

\[
 e_1^T(I-XG)^{-1}(X-C)(I-GC)^{-1}e_1 .
\]

Bounding each inverse by \(1/(1-|g|)\) suffices here. [obstruction.py](obstruction.py) uses the rational check

\[
 |\Gamma_g(C)|>0.3163>\tau,\qquad
 (|\Gamma_g(C)|-0.3163)^2>
 \frac{\delta^2-e^2}{(1+e)(1-|g|)^4}.
\]

Therefore every passive correction within the allowance fails, even before imposing reciprocity. This is a simple control that a more sophisticated solver should also recognize.

**A stronger cheap bound.** For a contraction \(A\), let \(a=(I-GA)^{-1}e_1\) and \(b=Aa\). Then \(a=(1,g b_2)^T\), \(b_1=\Gamma_g(A)\), and \(\|b\|\le\|a\|\). It follows that
\(\|a\|^2\le(1-|g\Gamma_g(A)|^2)/(1-|g|^2)\).
Using the two incident vectors for \(X^T\) and \(C\) in the difference identity, and \(\Gamma_g(X^T)=\Gamma_g(X)\), gives

\[
 |\Gamma_g(X)-\Gamma_g(C)|
 \le
 \frac{\sqrt{(1-|g\Gamma_g(X)|^2)(1-|g\Gamma_g(C)|^2)}}{1-|g|^2}
 \|X-C\|_2.
\]

Both endpoints must be contractions for this argument. Applying it to a nonpassive measurement can invalidate the bound.

## 2. The same loaded wave satisfies both scalar tests, yet no complete matrix passes

Choose the smallest \(t\) on the grid of integer millionths between 1 and 2 such that \(\Gamma_g(C(t))\le\tau\). The formula \((2-t^2)/(2+t^2)\) makes this monotone. Set \(C=C(t)\), \(y=\Gamma_g(C)\), \(z=C_{21}/(1-g C_{22})\), \(v=(1,gz)^T\), \(w=(-gz,1)^T\) and

\[
 D=\begin{bmatrix}3/5&4/5\\4/5&-3/5\end{bmatrix},
 \qquad
 S=C+\delta D+0.006\,ww^T .
\]

The final term leaves the incident vector \(v\) unchanged in the sense that \(ww^Tv=0\). Two separate reciprocal checks can supply the same passing wave.

* \(C\) is passive and sends \(v\) to \((y,z)^T\).
* \(S-\delta D\) is within the error allowance and sends \(v\) to that same outgoing vector.

Consequently any mixture of the passivity and error inequalities that examines only this one incident wave permits its reflection. A full contraction within budget does exist, namely \(S/(1+\delta)\). The remaining question is whether any full in-budget reciprocal contraction can pass.

### A rational obstruction involving both columns

Use the unnormalized feedback variable \(Y=X(I-GX)^{-1}\), which differs from the normalized port change used for interpolation. Here \(G=\operatorname{diag}(0,g)\). Write \(V=I+GY\), \(E=Y-SV\). Then every allowed \(X\) gives a complex symmetric \(Y\) with \(Y_{11}=\Gamma_g(X)\) and

\[
 Y^*Y-V^*V\le0,\qquad E^*E-\delta^2 V^*V\le0.
\]

For \(k=0.003,\ m=0.00005\), the real symmetric matrix \(W=[[1,k],[k,m]]\) is positive definite. The checker computes a positive rational \(\lambda\). Explicitly let \((e_1',e_2')^T=(y,z)^T-Sv\), and set

\[
 \lambda=-\frac{-g S_{12} e_1'+(1-gS_{22})e_2'-\delta^2 g^2 z}
                 {(1-g^2)z}.
\]

It cancels the derivative in the second wave component in the first-column test. Any allowed candidate must obey

\[
 F(Y)=\operatorname{tr} W\big[\lambda(Y^*Y-V^*V)
                  +E^*E-\delta^2 V^*V\big]\le0 .
\]

This quadratic is convex in real and imaginary parts. Its quadratic matrix factors are \(I-G^*G>0\) and \((I-SG)^*(I-SG)-\delta^2 G^*G>0\). The latter has leading entry one and scalar Schur complement \(|1-gS_{22}|^2-\delta^2 g^2>0\), checked directly. Real data and real weights give \(F(Y)\ge F(\operatorname{Re}Y)\) by separating the real and imaginary columns.

Set the real first entry to \(a=0.316229>\tau\). Minimize this real quadratic over the other two independent entries of the symmetric matrix. The program recovers its Hessian and linear terms by exact centered differences, solves the two equations with rational arithmetic and checks vanishing derivatives of both free variables. It then checks a strictly positive value and a strictly negative first derivative in the first entry. The supporting affine function is therefore strictly positive at **all** real matrices with first entry \(\le a\). This contradicts the required inequality whenever \(|Y_{11}|\le\tau\). A full fit under the mask does not exist.

## Reproduction and limits

Run Python 3.11 or later with assertions enabled.

~~~text
python -B obstruction.py
~~~

The printed matrix fields and multipliers are rational. Decimal readings of responses and objective values are for convenience only. The first example is settled by a simple norm argument. The second isolates a limitation of single-incident-wave checks. A numerical convex solver over both columns is also an appropriate competitor. Neither example justifies accepting or rejecting a measured device without a valid model for the allowed perturbations.

In the first case the squared reflection moves from roughly 0.099544 at the raw source to 0.100837 at the feasible contraction \(C\). In the second, the selected first-column reflection magnitude is about 0.316227293, only \(4.73\times10^{-7}\) below the 10 dB threshold. The joint proof forces the magnitude above 0.316229. These small deliberate gaps make exact arithmetic useful and also limit the practical size of this demonstration.
