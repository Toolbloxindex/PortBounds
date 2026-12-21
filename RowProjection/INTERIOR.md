# Can an interior split be strictly better?

Supplement to the frozen Gram split plan. Written after the 96-case run. The two-column examples already show two strict endpoint failures, but their maximizing split has rank one with full-rank lower Gram matrix. This leaves an important distinction.

1. With full-rank $S$, positive budget $0<h<\|A\|_*$ and a strict advantage over both endpoints, the optimal split **cannot** be positive definite. The reconstruction in [SPLIT.md](SPLIT.md) gives $XL^{-1}C=0$ with $\operatorname{tr}C=h>0$.
2. Strictly positive *candidates* outperforming both endpoints exist in that setting. For any of the 18 two-column examples take $(1-e)X+eS/2$ with $e>0$ sufficiently small. Continuity preserves both strict comparisons and the commutator is multiplied by $1-e$.
3. In the actual optimization domain on the support of $S$, a noncommuting **maximizer** can be in the relative interior and beat both endpoints. Here is an exact example. The identity of the maximizing split matters since any equally good split would also maximize a weighted trace-root problem. At an intermediate budget the supporting cap is unique by [the supporting-cap proof](review/SPLIT_REVIEW.md), and so is the weighted maximizer by strict concavity.

## Rational example

Set $h=1$, $t=3/4$, $q=\sqrt{1+t^2}=5/4$, $W=e_1e_1^*$ and take

$$
 U=\operatorname{diag}(1,3/5,5/13),\quad
 V=\begin{bmatrix}0&4/5&0\\0&0&12/13\end{bmatrix},\quad
 J=\begin{bmatrix}1/2&0\\1&0\\0&1\end{bmatrix},\qquad
 P=J\begin{bmatrix}1&1/2\\1/2&1\end{bmatrix}J^* .
$$

Write $L=W+P$, $A=UL$, $B=UW$, $T=[VP;tP]$, $S=T^*T$, $X=PV^*VP$.
Then $[U;V]$ is an isometry, $L>0$, $A_{11}>1$, $VW=0$. The support of each of $S,X,S-X$ is exactly the two-dimensional range of $P$. The restriction of $X$ to this subspace is positive definite, as is that of $S-X$. Direct multiplication gives $SX\ne XS$.

The residual has modulus $qP$. The lower bound at $X$ is equal to its trace since $|[A;VP]|=L$ and $|tP|=tP$. Both sides thus give $45/16$ exactly.

At $X=0$, sharpness of the weighted stack inequality would force $|T|$ to be proportional to $qP$, impossible since $SP\ne PS$. At $X=S$, equality in the triangle bound would require a common norming contraction for $[B;0]$ and $[A-B;T]$. On $e_1$ it must agree with $[U;0;0]$, and on $\operatorname{ran}P$ it must agree with $[U;V;tI]/q$. It is isometric on their span, as the positive defect operator kills both subspaces. The two images have inner product $\langle e_1,y\rangle/q$ for any $y\in\operatorname{ran}P$, contradicting preservation of the inner product when $y=P e_1$. This proves both inequalities are strict.

Run `python -B -S interior.py` for the underlying rational identities. The strictness proof uses the equality arguments above.
