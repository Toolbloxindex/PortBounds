# Nearest nuclear-norm approximants with prescribed zero rows

**Private research note · 21 December 2026 · primary claims and proof**

Suppose a matrix represents a linear map, and its output must lie in a chosen subspace. Orthogonal coordinates put the excluded outputs in the last rows. A budget on the sum of singular values and an error measured by that same sum give a small convex problem. The questions here concern its actual set of solutions. Can we tell whether the answer is unique before solving the optimization? Which ties at zero excluded output can be approached when the excluded output has a given rank?

The answers depend on rank and one scalar computed from a Schur complement. In two columns every nonzero perturbation has a unique answer. With three columns uniqueness can fail. The distinction between limits of optimal answers and limits of **unique** optimal answers matters even in dimension three.

## 1. Set-up

Work over the real or complex field. Write $^*$ for adjoint, use $\langle X,Y\rangle=\operatorname{Re}\operatorname{tr}(X^*Y)$, and denote the nuclear norm by $\|\cdot\|_*$ and the operator norm by $\|\cdot\|_2$. Set

$$
M=\begin{bmatrix}A\\ T\end{bmatrix},\quad A\in\mathbb F^{m\times n},\quad
T\in\mathbb F^{k\times n},\quad
f(A,T)=\min_{\|B\|_*\le1}\left\|\begin{bmatrix}A-B\\ T\end{bmatrix}\right\|_*.
$$

Let $\mathcal P(A,T)$ be the set of minimizing top blocks. The unit radius is without loss for every strictly positive budget by homogeneity. At radius zero the feasible set is a singleton. An optimum exists by compactness.

**Support reduction.** Every optimizer has columns in $\operatorname{ran} A$ and rows in the row space of $M$. For the first statement project on the left onto $\operatorname{ran} A$. Feasibility is preserved and the residual Gram matrix loses the positive semidefinite summand $B^*(I-P)B$. For the second, right project onto $\operatorname{ran} M^*$ and use the Gram matrix in the opposite order. If either summand is nonzero, no eigenvalue increases and at least one decreases, by eigenvalue monotonicity and the trace. The same strict inequality therefore holds for the sum of the square roots.

If $\|A\|_*\le1$, taking $B=A$ attains $\|T\|_*$, uniquely by that same strict argument. In the rest of the note assume $\|A\|_*>1$ unless otherwise stated. For a single input restrict the column domain to the row space of $M$, of dimension $N$. Use the polar decomposition

$$
M=WH,\qquad H=(M^*M)^{1/2}>0,\qquad W=\begin{bmatrix}U\\ V\end{bmatrix},\quad W^*W=I_N.
$$

Write $p=\operatorname{rank}T$, $K=\ker V$, $q=\dim K=N-p$. Let $G$ denote the **short of $H$ to $K$**, the greatest positive semidefinite $C\le H$ whose range is contained in $K$. With $J$ any isometry onto $K$,

$$
G=J(J^*H^{-1}J)^{-1}J^*,\qquad \gamma=\operatorname{tr}G.
$$

Set $G=0$ when $K=0$. In the splitting $K\oplus K^\perp$, subtracting the candidate $C$ only affects the top block of $H$. Completing the square gives exactly $0\le C_{11}\le H_{11}-H_{12}H_{22}^{-1}H_{21}$. The upper endpoint is the inverse of the compression of $H^{-1}$ by block elimination. In particular $G$ has rank $q$ and $H-G$ has rank $p$. The same conclusions are immediate when one block is empty.

## 2. A scalar test for the full optimization problem

**Theorem 1.** If $\gamma\ge1$ then $f(A,T)=\operatorname{tr}H-1$ and

$$
\mathcal P(A,T)=\{UC:\ 0\le C\le G,\ \operatorname{tr}C=1\}.
$$

If $\gamma<1$ the distance is strictly larger, and the optimizer is unique. Thus there are multiple optimizers **exactly when** $\gamma>1$ and $N-p\ge2$. Every optimizer has at least one of the properties

$$
\operatorname{rank}\begin{bmatrix}A-B\\T\end{bmatrix}=p
\quad\text{or}\quad
\operatorname{rank}B\le N-p .
$$

When the optimum is unique and $N-p\ge2$, the first property always holds.

**Proof.** A contraction $L$ pairs with a matrix $Z$ to at most $\|Z\|_*$. Equality holds exactly when $Z=L R$ with $R=|Z|=(Z^*Z)^{1/2}$ and $L$ is isometric on $\operatorname{ran}R$. Indeed, apply the operator bound to each singular-vector pair. Each nonzero term must attain its positive maximum, forcing $L$ to map the right vector to the left one. This argument works with the real part of the trace in the complex field.

First use $L=W$ for the lower bound $\operatorname{tr}H-1$. Equality forces both $[B;0]$ and $[A-B;T]$ to attain the dual bound. Here $[X;Y]$ denotes vertical stacking. Thus $[B;0]=WC$ with $0\le C\le H$, $VC=0$ and $\operatorname{tr}C=1$. Conversely these conditions suffice, so the bound is sharp precisely for $\gamma\ge1$. The map $C\mapsto UC$ is injective on the allowed support because $U$ is isometric on $K$. At $\gamma=1$ the only choice is $G$, leaving residual rank $p$. At $\gamma>1$ and $q=1$ the trace fixes the sole direction. At $\gamma>1$ and $q\ge2$ perturb $G/\gamma$ by a sufficiently small nonzero traceless Hermitian matrix supported on $K$ in either sign. Both inequalities remain true.

For the other regime, the elementary minimax theorem for a bilinear form on two compact convex balls gives

$$
f(A,T)=\max_{\|L\|_2\le1}\ \langle L,M\rangle-\|L_{\rm top}\|_2 .
$$

Indeed maximize the pairing with the residual, interchange minimum and maximum, and use duality of the two norms. Fix any dual optimum $L$ and write $\mu=\|L_{\rm top}\|_2$. If $\mu=1$, the displayed value is at most $\operatorname{tr}H-1$. Hence $\gamma<1$ forces $\mu<1$. Every primal optimum must attain equality at this same dual matrix. The residual is $L R$ for $R\ge0$ supported in $E=\ker(I-L^*L)$, and $T=L_{\rm bottom}R$. On $E$,

$$
\|L_{\rm bottom}x\|^2\ge(1-\mu^2)\|x\|^2 .
$$

Consequently $R$ is determined column by column by the fixed lower block, has rank $p$, and determines the primal answer uniquely. This proves all assertions. ∎

**A computable alternative.** With $Z$ an orthonormal basis for $\ker T$ in the reduced domain, $K=H\,\operatorname{ran}Z$. Therefore

$$
G=HZ(Z^*HZ)^{-1} Z^*H,\qquad
\gamma=\operatorname{tr}\big[(Z^*A^*AZ)(Z^*HZ)^{-1}\big].
$$

The formula follows by inserting any full column basis of $K$ in place of $J$ and cancelling the basis change. It avoids inverting the full polar factor.

**Sharp rank-only bounds on the test.** For a full-column-rank top block let $D=|A|$. The scalar $\gamma$ lies between the sums of the smallest and largest $q=n-p$ singular values of $A$. Both bounds are attained for every prescribed list of $p$ positive singular values of $T$, by putting $\ker T$ on the corresponding right singular subspaces of $A$.

To see the upper bound, $H\ge D$ by square-root monotonicity. Thus $\gamma$ is at most the trace of $D$ compressed to $\operatorname{ran}(D^{1/2}Z)$, by the formula above. For the lower bound $(Z^*HZ)^2\le Z^*H^2 Z=Z^*D^2 Z$. Taking square roots and reversing the positive inverses gives $\gamma\ge\operatorname{tr}(Z^*D^2 Z)^{1/2}$. The two trace bounds follow by eigenvalue interlacing. For a direct justification of the square-root order, apply inverse order to $X+tI$ and integrate $X(X+tI)^{-1}/(\pi\sqrt t)$ over $t>0$. Diagonalization evaluates the integral as $\sqrt X$.

## 3. Limits with prescribed rank

For the unperturbed top block now set $r=\operatorname{rank}A$. Use a thin polar decomposition on its row space, writing $A=Q D$ with $D>0$ on this $r$-dimensional space and $Q^*Q=I_r$. All formulas on this domain extend by zero on $\ker A$. At zero lower block the set of answers is

$$
\mathcal P(A,0)=\{Q C: 0\le C\le D,\ \operatorname{tr}C=1\}
$$

by Theorem 1. Put $E=D-C$, $d=\operatorname{tr}D-1>0$. For fixed $1\le p\le\min(k,n)$, a limit means the limit of some sequence $B_j\in\mathcal P(A_j,T_j)$ with $A_j\to A$, $T_j\to0$, $\operatorname{rank}T_j=p$. In the unique-only question each $\mathcal P(A_j,T_j)$ must be a singleton.

**Theorem 2.** Among the above answers $B=QC$, the full cluster set consists exactly of those satisfying

$$
\boxed{\operatorname{rank}E\le p\quad\text{or}\quad\operatorname{rank}C\le n-p .}
$$

The unique-only cluster set consists exactly of those satisfying

$$
\boxed{\operatorname{rank}E\le p\quad\text{or}\quad
        (r=p+1\ \text{and}\ \operatorname{rank}C=1) .}
$$

These sets are unchanged if $A_j=A$ is required. In particular the unique-only cluster set can be empty. If $\|A\|_*\le1$, the solution $A$ is the only limit for either question, attained along every fixed-rank approach with $A$ fixed.

**Necessity.** Compactness and continuity of the minimized objective show that every limit is optimal at $(A,0)$. For all sufficiently large $j$ the unit budget is exceeded by $A_j$. Apply Theorem 1 at each $j$ and keep an infinite subsequence on one of its two rank alternatives. Ranks bounded above by an integer form a closed set, by vanishing of minors. Since $N_j\le n$, this proves the required alternative for all minimizers. For unique optima a subsequence failing the residual-rank alternative must satisfy $N_j-p\le1$. The rank of $B_j$ is then at most one. Since $N_j\ge r$ eventually, $r\le p+1$. If $r\le p$ the residual condition already holds. Otherwise $r=p+1$ and the limiting trace-one $C$ has rank one.

**Realization when the residual has low rank.** For $s=\operatorname{rank} E\le p$ take a partial isometry $L$ into the lower output space with initial space $\operatorname{ran} E$. Set $T_\epsilon=\epsilon L E$ in the reduced domain. The candidate $QC$ has distance $\sqrt{1+\epsilon^2}\,d$. The contraction

$$
L'=\frac{1}{\sqrt{1+\epsilon^2}}
       \begin{bmatrix}Q\\ \epsilon L\end{bmatrix}
$$

extended by zero on the unused domain attains this dual value. Its top norm is strictly below one, giving uniqueness by the injectivity argument in Theorem 1. For $s=p$ the required path is already constructed.

If $s<p\le r$, replace $E$ by positive semidefinite $E_j\le D$ of trace $d$, rank $p$ and limit $E$. To verify existence, choose a $p$-dimensional space $F\supset\operatorname{ran}E$ and let $G_F$ be the short of $D$ to $F$. It dominates $E$ and has rank $p>s$, so $\operatorname{tr}G_F>d$. A convex mixture with vanishing positive weight on $dG_F/\operatorname{tr}G_F$ has all desired properties. Use the preceding argument with $\epsilon_j\downarrow0$, $C_j=D-E_j$.

If $p>r$, first use the same construction at rank $r$. Append $p-r$ independent singular directions of size $\epsilon_j$ supported on $\ker A$ in orthogonal unused bottom output directions. The original upper solution, extended by zeros, stays optimal. Indeed the stacked input is an orthogonal direct sum. Extend its dual witness by an isometry on the new lower directions, leaving the top dual norm strictly below one. This adds exactly the nuclear norm of the appended directions to both primal and dual values. This proves unique realization whenever $\operatorname{rank}E\le p$.

**Realization when the candidate has low rank.** First suppose $r=n$ and choose a subspace $K_0$ of dimension $n-p$ containing $\operatorname{ran}C$. Let $G_0$ be the short of $D$ to $K_0$. Since $C\le G_0$ its trace is at least one. If it equals one then $C=G_0$ and $E$ has rank $p$, already covered. Otherwise take a partial isometry $L$ with initial space $K_0^\perp$ into the lower output space and use

$$
T_\epsilon=\epsilon L D,\qquad
H_\epsilon=(D^2+T_\epsilon^* T_\epsilon)^{1/2},\qquad
K_\epsilon=H_\epsilon D^{-1}K_0 .
$$

Indeed $K_\epsilon$ is the kernel of $T_\epsilon H_\epsilon^{-1}$. These subspaces converge to $K_0$ by a continuous change of basis. The corresponding shorts $G_\epsilon$ converge to $G_0$, by the formula in Section 1. In particular their traces exceed one eventually.

There are feasible $C_\epsilon\to C$ with $C_\epsilon\le G_\epsilon$ and trace one. To see this explicitly, choose orthonormal frames $J_\epsilon$ of $K_\epsilon$ converging to $J_0$ by orthonormalizing $H_\epsilon D^{-1}J_0$. Put $P_\epsilon=J_\epsilon^*G_\epsilon J_\epsilon$ and $R=P_0^{-1/2}J_0^* C J_0P_0^{-1/2}$. Then $0\le R\le I$ and $X_\epsilon=J_\epsilon P_\epsilon^{1/2}R P_\epsilon^{1/2}J_\epsilon^*$ converges to $C$ and is dominated by $G_\epsilon$. If its trace exceeds one, divide by the trace. If smaller, mix toward $G_\epsilon$ to reach one. The correction goes to zero. The top polar blocks converge to $Q$, so Theorem 1 supplies the desired limiting optimizers. They are unique whenever $\dim K_0=1$.

For $r<n$ and $\operatorname{rank}C\le n-p$, let $p_0=\max(0,p-(n-r))$. In the $r$-dimensional active domain we have $\operatorname{rank}C\le r-p_0$. Use the previous construction there with lower rank $p_0$, or simply keep $C$ if $p_0=0$. Add $p-p_0$ orthogonal bottom directions on $\ker A$ as above. The same extension of a dual witness proves optimality. This establishes the full-cluster formula, including ties on the enlarged domain. For the extra unique-only case $r=p+1$ and $\operatorname{rank}C=1$, work entirely on the $r$-dimensional active domain at rank $p$ with a one-dimensional $K_0$. Leave all inactive directions zero. Uniqueness survives by support reduction. ∎

**Why rank conditions differ.** Take $A=I_3$ and $p=1$. At $T=0$ any positive semidefinite trace-one matrix is allowed. At rank one, the full cluster set consists of precisely the singular ones. No unique-only limit exists, since $\operatorname{tr}E=2$ and $0\le E\le I$ force $\operatorname{rank}E\ge2$. Every nonzero rank-one lower row in this example leaves a full face of optimal answers. At $p=2$ all nearby answers for fixed $A$ are unique. Their limits have $\operatorname{rank}E\le2$ or $\operatorname{rank}C=1$, equivalently an eigenvalue of $C$ equals one. At $p=3$ every unperturbed answer can occur as the limit of unique solutions.

## 4. What a fixed direction selects

Now take $A=Q D$ of full column rank and $T_\epsilon=\epsilon F$ for a fixed nonzero $F$ of rank $p$. One can find the complete set of limits without evaluation at any small positive $\epsilon$.

Define the compact convex set $\mathcal E=\{E:0\le E\le D,\ \operatorname{tr}E=d\}$ and the extended functional

$$
\phi(E)=
\begin{cases}
\operatorname{tr}(F E^\dagger F^*) & \ker E\subseteq\ker F,\\
+\infty & \text{otherwise}.
\end{cases}
$$

Here $\dagger$ means the inverse on the range extended by zero. Define $K_0=\ker(FD^{-1})$ and let $G_0$ be the short of $D$ to $K_0$. Write $\gamma_0=\operatorname{tr}G_0$.

**Theorem 3.** The quadratic coefficient and cluster set along this ray are

$$
f(A,\epsilon F)=d+\frac{\epsilon^2}{2}\min_{E\in\mathcal E}\phi(E)+o(\epsilon^2),\qquad
\{Q(D-E):E\in\arg\min_{\mathcal E}\phi\}.
$$

If $\gamma_0\ge1$, the minimizing $E$ are precisely $D-C$ with $0\le C\le G_0$ and $\operatorname{tr}C=1$. If $\gamma_0<1$, the minimizing $E$ is unique and has rank $p$. In the latter case the function value is strictly larger than $\phi(D)$ at the optimum. This reduces the selection problem to a convex optimization over positive semidefinite matrices in the original column dimension.

**Expansion and outer inclusion.** The identity

$$
\phi(E)=\sup_Y\left(2\langle Y,F\rangle-\operatorname{tr}(YEY^*)\right)
$$

follows by diagonalizing $E$ and completing squares in each column. It includes the infinite case by scaling a column on $\ker E$. Thus $\phi$ is convex and lower semicontinuous. A positive definite feasible point is $dD/\operatorname{tr}D$, so the minimum exists and is finite.

For finite $\phi(E)$ try $B=Q(D-E)$ unchanged. The residual nuclear norm is $\operatorname{tr}(E^2+\epsilon^2 F^*F)^{1/2}$. The squared matrix vanishes on $\ker E$, and on the complementary support $E$ is invertible. Differentiation with respect to $\epsilon^2$ gives the coefficient $\phi(E)/2$. For detail, the first derivative $X$ of the square root on that support solves $EX+XE=F^*F$. The derivative exists by the implicit function theorem since the linearization has multipliers $\lambda_i+\lambda_j>0$ in an eigenbasis of $E$. The diagonal entries give the claimed trace.

For the matching bound take optimizers $B_\epsilon$ along any sequence converging to $Q(D-E_0)$. For every fixed $Y$ the block column $[Q(I-\epsilon^2 Y^*Y)^{1/2};\epsilon Y]$ is an isometry for sufficiently small $\epsilon$. Pair it directly with the residual. The constant term is $\operatorname{tr}D-\langle Q,B_\epsilon\rangle\ge d$, the top quadratic contribution tends after division by $\epsilon^2$ to $-\operatorname{tr}(Y E_0 Y^*)/2$, and the bottom contributes $\langle Y,F\rangle$. Therefore the subsequential lower coefficient is at least $\phi(E_0)/2$ on taking the supremum. Compactness makes this argument applicable to every subsequence. It proves the expansion and forces every limit to minimize $\phi$.

**Characterizing the minimum.** The fixed test $Y_0=FD^{-1}$ gives $\phi(D-C)\ge\phi(D)+\operatorname{tr}(Y_0 C Y_0^*)$. Equality with $\phi(D)$ occurs precisely when $Y_0 C=0$, since then $Y_0(D-C)=F$ and $Y_0$ attains the supremum. Feasibility of this equality is exactly $\gamma_0\ge1$. For $\gamma_0>1$ all solutions are limits along the *specified ray* by the moving-frame construction of Section 3, since $K_\epsilon=H_\epsilon D^{-1}K_0$ also holds for this $F$. At equality the only candidate is $G_0$.

For $\gamma_0<1$ we prove uniqueness. Minimax applied to the displayed variational form interchanges the compact minimization over $\mathcal E$ and concave maximization over $Y$. The dual maximum is attained since evaluating at any feasible positive definite $E$ bounds the dual objective above by a coercive concave quadratic. Fix a maximizing $Y$. Every minimizing $E$ then satisfies $YE=F$. Each corresponding $C=D-E$ minimizes $\operatorname{tr}(Y^*Y C)$ over $0\le C\le D,\ \operatorname{tr}C=1$. There is a common real multiplier $\theta$ for the trace such that every such $C$ minimizes $\operatorname{tr}((Y^*Y-\theta I)C)$ over the order interval. For example take a supporting slope at $1$ of the convex minimum as a function of the prescribed trace, whose domain is $[0,\operatorname{tr}D]$. The chosen trace is strictly interior.

The multiplier is positive. A negative multiplier forces $C=0$. A zero multiplier forces $YC=0$, hence $Y=FD^{-1}$, contradicting $\gamma_0<1$. Set $C=D^{1/2}P D^{1/2}$. The only freedom in a minimizer $0\le P\le I$ is on the kernel of $D^{1/2}(Y^*Y-\theta I)D^{1/2}$, by diagonalizing this Hermitian matrix and minimizing each diagonal contribution. A zero or one diagonal entry of a positive contraction forces the corresponding off-diagonal entries to vanish. Consequently the range of any difference $C_1-C_2$ lies in $\ker(Y^*Y-\theta I)$. Yet $Y(C_1-C_2)=0$ since $YE_i=F$. Positivity of $\theta$ forces $C_1=C_2$.

Existence of a subsequential limit proves realization of this unique point. By continuity of the short along this ray, $\gamma_\epsilon<1$ for sufficiently small $\epsilon$. Theorem 1 bounds the limiting residual rank by $p$. Finiteness of $\phi$ gives the opposite inequality. ∎

**Discontinuity of any choice.** If $\operatorname{rank}A=r\ge2$ and $\|A\|_*>1$, no rule picking a minimizer at every input can be continuous at $(A,0)$. This remains true if only approaches with $A$ fixed and a specified rank $1\le p\le\min(k,n)$ are allowed. First take $r=n$. Let $q=n-p$.

* If the sum of the $q$ largest eigenvalues of $D$ exceeds one, there is an open neighborhood of $q$-dimensional subspaces $K$ with $\operatorname{tr}G_K>1$. Take rays with $K_0=K$, possible by choosing $F=LD$ with $\ker L=K$ and rank $p$. A common limit would have to be supported on every one of these subspaces. Their intersection is zero, since an arbitrarily small rotation can remove any nonzero vector. This contradicts trace one.
* Otherwise the sum of the $p$ smallest eigenvalues of $D$ is at least $d$. For $p<n$, take two different $p$-dimensional eigenspace spans and scale the restriction of $D$ to each to trace $d$. Each gives an allowable $E$ of rank $p$, realized as a constant unique choice along its own ray by Section 3. For $p=n$, use two distinct positive definite $E$ strictly below $D$ of trace $d$ by perturbing $dD/\operatorname{tr}D$ in opposite traceless directions.

When $r<n$ apply the same reasoning on the active domain with $p'=\min(p,r)$. For $p>r$ use the orthogonal extension for unique choices from Section 3. For $p\le r$ support reduction preserves exactly the active optimizers. The converse follows by compactness when $\|A\|_*\le1$ or $r\le1$, since the optimizer at the limit is then unique.
