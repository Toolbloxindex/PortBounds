# An exact distance formula by splitting the lower Gram matrix

This note uses the same nuclear norm in the objective and in the constraint. Let $A,T$ be real or complex matrices with the same number of columns. Define

$$
f_h=\min_{\|B\|_*\le h}\left\|\begin{bmatrix}A-B\\T\end{bmatrix}\right\|_*,
\qquad h\ge0,\quad D=|A|,\quad S=T^*T .
$$

Write $|A|=(A^*A)^{1/2}$. The case $h\ge\operatorname{tr}D$ has the unique solution $A$. For smaller budgets, both blocks matter.

## Result

**Theorem 4.** For $0\le h\le\operatorname{tr}D$,

$$
\boxed{ f_h=\max_{0\le X\le S}
\sqrt{\left(\operatorname{tr}\sqrt{D^2+X}-h\right)^2+
          \left(\operatorname{tr}\sqrt{S-X}\right)^2}. }
$$

The formula is exact even when the blocks have deficient or different ranks. One can recover an optimizer by solving strictly concave maximizations on the support of $S$ and inverting a continuous nondecreasing scalar function. It is not necessary to assume that the optimal $X$ commutes with $S$.

Discard the common nullspace of $A$ and $T$ for the computations below. On this reduced space set $H=\sqrt{D^2+S}>0$. Use the [shorted-operator test](THEOREMS.md), now at budget $h$. Denote by $\gamma$ the trace of the short of $H$ to $\ker(TH^{-1})$. When $h\le\gamma$, take $X=S$ and any $C$ supported there with $0\le C\le H$ and $\operatorname{tr}C=h$. Set $B=AH^{-1}C$. If $\gamma<h<\operatorname{tr}D$, take the unique maximizer for a scalar $\alpha>0$,

$$
X_\alpha=\arg\max_{0\le X\le S}\big(\operatorname{tr}\sqrt{D^2+X}
                                      +\alpha\operatorname{tr}\sqrt{S-X}\big).
$$

Put $L=\sqrt{D^2+X_\alpha}$ and $R=\sqrt{S-X_\alpha}$. Vary $\alpha$ until

$$
c(\alpha)=\operatorname{tr}C=h,\qquad C=L-R/\alpha .
$$

Then the desired unique answer is $B=AL^{-1}C$. The scalar $c$ increases from $\gamma$ to $\operatorname{tr}D$ in the weak sense. It may have an initial plateau. At an interior budget $\gamma<h<\operatorname{tr}D$ both $\alpha$ and the maximizing split in the boxed formula are unique. Computing the inner maximizer is still an optimization problem. No claim of computational advantage in all regimes follows from the formula.

## Proof

**Lower bounds.** For any vertical stack $[Y;Z]$,

$$
\|[Y;Z]\|_*\ge\sqrt{\|Y\|_*^2+\|Z\|_*^2}.
$$

Indeed stack polar factors multiplied by the cosine and sine of an angle in the first quadrant. The stack is a contraction. Pair and maximize over the angle. For any allowed $X$, replace the bottom rows $T$ by the two blocks $X^{1/2}$ and $(S-X)^{1/2}$. This preserves the residual Gram matrix. Group the first of these two blocks with $A-B$ and apply the triangle inequality to that stack. This proves the claimed lower bound for each $X$. It also gives an affine lower bound valid even for larger budgets $s$,

$$
f_s\ge\frac{\operatorname{tr}\sqrt{D^2+X}-s+
 \alpha\operatorname{tr}\sqrt{S-X}}{\sqrt{1+\alpha^2}} .
$$

At $h=\operatorname{tr}D$ the split $X=0$ is sharp. For $h\le\gamma$ equality at $X=S$ follows by subtracting an allowed $C$ from the positive polar factor, exactly as in Theorem 1. This covers $S=0$. Empty domains are trivial. Assume next $S\ne0$.

**The weighted problem.** Work on $J=\operatorname{ran}S$ when differentiating $R$. In every feasible direction $X$ is supported on $J$. A maximum exists by continuity on a compact set. At a maximizer $L$ is positive definite on the reduced full domain and $R$ is positive definite on $J$. To verify this mix $X$ a fraction $t$ toward $S/2$. In either squared argument, every originally positive eigenvalue decreases by at most a fraction $t$ by monotonicity of eigenvalues. Every zero eigenvalue on the indicated domain becomes at least a positive constant times $t$, since both midpoint arguments are positive definite on the relevant domains. Any singularity would give a gain of order $\sqrt t$ at cost $O(t)$ and so could not maximize. The maximum is unique. On positive definite matrices strict concavity of trace square root follows by two differentiations of $P(t)^2=Y+tZ$. If $Z\ne0$ then $P'\ne0$ and $\operatorname{tr}P''=-\operatorname{tr}(P^{-1}(P')^2)<0$. Apply this on the line between any two supposed maximizers. Compactness and uniqueness imply continuity of $X_\alpha$ for $0<\alpha<\infty$.

The supporting linear functional in the weighted maximization has derivative $(L^{-1}-\alpha R^{-1})/2$ compressed to $J$. This follows by the Sylvester derivative used in Theorem 3. Since $S-X$ is strictly positive on $J$, every sufficiently small positive semidefinite increment is feasible there. Decreasing $X$ along itself is also feasible. Consequently

$$
J^*L^{-1}J\le\alpha R_J^{-1},\qquad
X L^{-1} R=\alpha X ,
$$

where in the first display $J$ also denotes an isometric frame for the subspace and $R_J=J^* R J$. For the second identity use the zero trace pairing with the positive slack, which forces the product to vanish, then multiply by $R_J$. By the short formula, or by comparing $L^{-1/2}R^{1/2}$ with its adjoint in operator norm,

$$
C=L-R/\alpha\ge0,\qquad XL^{-1}C=0 .
$$

**Recovering an exact feasible point.** The block column $W=[A;X^{1/2}]L^{-1}$ is isometric. Since $X^{1/2}L^{-1}C=0$, one has $WC=[B;0]$ for $B=AL^{-1}C$. Thus $\|B\|_*=\operatorname{tr}C$. The residual of the first grouped stack is $W R/\alpha$. Stacking it with $R$ gives exactly $\sqrt{1+\alpha^2}\operatorname{tr}(R)/\alpha$ in nuclear norm. This attains both lower bounds at budget $c(\alpha)$.

**Every intermediate budget occurs.** At each $\alpha$, the affine lower bound touches the function $f$ at $c(\alpha)$ and has slope $-1/\sqrt{1+\alpha^2}$. For $\alpha_1<\alpha_2$ compare the two lines at both points of contact. The larger slope cannot touch at a smaller budget. Also $c(\alpha)\ge\gamma$, because a line of slope greater than $-1$ could not touch the interior or left endpoint of a nontrivial interval on which $f_h=\operatorname{tr}H-h$.

As $\alpha\to\infty$, the unique maximizer of the dominant term is $X=0$ by strict trace monotonicity, hence $c(\alpha)\to\operatorname{tr}D$. As $\alpha\downarrow0$, the dominant term forces $X_\alpha\to S$ and $L\to H$. Since $0\le C\le L$, every cluster value $C_0$ satisfies $0\le C_0\le H$ and $S H^{-1} C_0=0$ by the product identity. This places its range in $\ker(TH^{-1})$. Hence its trace is at most $\gamma$. The reverse inequality was proved by the contact lines. Continuity now proves the formula for every budget.

**Uniqueness in the intermediate regime.** For $h>\gamma$, Theorem 1 gives a unique top block $B$ by rescaling. Write $Z=[A-B;T]$ and $P=|Z|$. At a weighted solution $C=|B|$ is fixed and $R/\alpha=P/\sqrt{1+\alpha^2}$. Expanding $H^2=L^2+R^2$ gives

$$
H^2=C^2+P^2+\frac{CP+PC}{\sqrt{1+\alpha^2}} .
$$

Two distinct positive $\alpha$ at the same budget would force $CP+PC=0$. Taking trace and using positivity gives $CP=0$, so $H=C+P$. But this attains the full-stack triangle bound $\operatorname{tr}H-h$, contrary to $h>\gamma$. Finally any maximizing split of the boxed expression has $X\ne S$ and positive first component since $h<\operatorname{tr}D$. It must maximize the weighted expression in its own positive direction, with $\alpha=\operatorname{tr}R/(\operatorname{tr}L-h)$. This forces $c(\alpha)=h$. Uniqueness for the weighted problem finishes the argument. ∎

## Exact example where both endpoints miss

Let $h=1$ and

$$
P=\begin{bmatrix}1&1/2\\1/2&1\end{bmatrix},\quad
C=\operatorname{diag}(1,0),\quad L=P+C,\quad
U=\operatorname{diag}(1,3/5),\quad v=[0,4/5],\quad \alpha=3/4 .
$$

Take $A=UL$, $T=[vL;\alpha P]$ and $X=(vL)^*(vL)$. Then $[U;v]$ is isometric, $vC=0$, and $R=\alpha P$. The split lower bound is $5/2$. The feasible $B=UC$ attains it. Here $T$ has full column rank, so $\gamma=0$, and this maximizing split is unique. It is nonzero and differs from $S$. Since $X$ and $P^2$ do not commute, $X$ and $S$ do not commute. Thus neither endpoint, nor even a search restricted to splits commuting with $S$, attains the answer. The rational checker verifies these identities without a numerical optimizer.

## A second proof via contractions

This argument arose in the independent review. It separates the distance identity from all smoothness questions. Write $\mu^2+t^2=1$ with both parameters nonnegative. Then

$$
\max_{\|Y\|_2\le1,\ \|Y_{\rm top}\|_2\le\mu}
   \langle Y,[A;T]\rangle
=\max_{0\le X\le S} \mu\operatorname{tr}\sqrt{D^2+X}+t\operatorname{tr}\sqrt{S-X}.
$$

For the less immediate inequality write $Y=[\mu P;D_0]$ with $P$ contractive, using $P=0$ if $\mu=0$. Put $J=(I-P^*P)^{1/2}$ and $N=[\mu J;t I]$. Then $D_0^*D_0\le N^*N$, hence $D_0=C_0 N$ for a contraction $C_0$. Define it first on the range of $N$ by sending $Nx$ to $D_0x$ and extend by zero on the orthogonal complement. Split $C_0^*T=[T_1;T_2]$ and take $T_3=(I-C_0 C_0^*)^{1/2}T$. The three Gram matrices sum to $S$. The pairing equals

$$
\mu\langle[P;J],[A;T_1]\rangle+t\langle[I;0],[T_2;T_3]\rangle .
$$

Both testing columns are isometries, so $X=T_1^*T_1$ gives the upper bound. Conversely, for any split write $T_1=X^{1/2}$, $T_2=(S-X)^{1/2}$. There is an isometry on the range of $T$ taking $T$ to $[T_1;T_2]$, since their Gram matrices agree. Stacking the polar factors of $[A;T_1]$ and $T_2$ with coefficients $\mu,t$ gives a contraction with top norm at most $\mu$. Pull its bottom rows back by the adjoint of the partial isometry just constructed. This preserves the pairing and cannot increase either norm. This proves the identity.

Now use the minimax formula from Theorem 1 with penalty $-h\|Y_{\rm top}\|_2$. Optimizing over $\mu$ with the relaxed inequality gives that same value, since the best penalty for any fixed $Y$ occurs at its top norm. Maximizing over the quarter-circle gives exactly the boxed distance formula.

There is also a direct reconstruction check. For a maximizing split at an intermediate budget, take the weights proportional to $(\operatorname{tr}L-h,\operatorname{tr}R)$. Both are positive. Equality in the stack lower bound forces $|[A-B;X^{1/2}]|=\mu |[A-B;T]|$ and $R=t|[A-B;T]|$. Indeed the weighted stack of the two polar factors norms the full residual. Each individual factor is then isometric on its right support, since equality is necessary in the sum of two positive weighted contraction bounds. Here the relevant right support is that of the full residual. Equality in the triangle bound on the first group yields $L=|B|+\mu R/t$ by a common polar factor. Thus $L$ is invertible on the reduced domain because $L$ and $R$ have no common null vector there. This gives $C=|B|=L-\mu R/t$ and $B=AL^{-1}C$ as before.
