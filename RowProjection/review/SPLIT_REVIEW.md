# Alternative support proof of the director's positive split formula

Work on the reduced column domain of M=[A;T] with full column rank. Denote the nuclear radius by h≥0. Write

    P = T*T,     D = |A|,     H=|M|,
    L_X=√(D²+X),         R_X=√(P−X),
    l_X=tr L_X,           r_X=tr R_X,

for 0≤X≤P. Let f(h) denote the minimum residual nuclear norm, and define the capped support function

    g(μ) = max 〈W,M〉 over contractions W with ||Wtop||₂≤μ,    0≤μ≤1.

Then

    g(μ) = max_X μ l_X + √(1−μ²) r_X,
    f(h) = max_μ (g(μ)−μh)
         = max_X hypot(max(l_X−h,0),r_X).

For h<||A||* the truncation in the last expression is vacuous.

## Capped support

Take any eligible W=[μQ;B] with Q a contraction, taking Q=0 if μ=0. Write t=√(1−μ²). The matrix N=[μ√(I−Q*Q); t I] satisfies N*N=I−μ²Q*Q≥B*B. There exists a contraction C with B=C N. Indeed define C(Nx)=Bx on the range and extend by zero on its orthogonal complement. This elementary factorization is related to [Douglas's range inclusion theorem](https://doi.org/10.1090/S0002-9939-1966-0203464-1).

Put [T₁;T₂]=C*T and T₃=√(I−C C*) T. Then T₁*T₁+T₂*T₂+T₃*T₃=P. With X=T₁*T₁ we have

    〈W,M〉 = μ〈[Q;√(I−Q*Q)],[A;T₁]〉 + t〈[I;0],[T₂;T₃]〉
             ≤ μ l_X+t r_X.

Conversely, for given X take T₁=√X and T₂=R_X. A partial isometry J with initial space ran T sends T to [T₁;T₂], since the two stacked Gram matrices agree. Pick norming contractions [Q;B₁] for [A;T₁] and B₂ for T₂. The single contraction W=[μ Q ; J*[μ B₁;t B₂]] is eligible since μ²+t²=1 and attains μ l_X+t r_X. This proves the support identity. Minimax and norm duality yield f(h)=max_W (〈W,M〉−h||Wtop||₂). Optimizing the cap and then exchanging the two maxima proves the distance formula.

## Endpoints and recovery

The function g is concave and nondecreasing by convexity of the capped support constraints. The split maximizing its value is unique for each μ by strict concavity of trace square root on the positive semidefinite cone (on the interior 0<μ<1 even one weighted term suffices). To justify that strictness directly, the integral representation of square root by resolvents reduces the assertion to strict convexity of tr(Y+sI)⁻¹ for s>0. Its second derivative along a nonzero Hermitian direction V is 2 tr(R V R V R)>0 with R=(Y+sI)⁻¹, by diagonalizing R. At μ=0 and μ=1 the unique splits are 0 and P respectively. Compactness gives continuity of the maximizing X as a function of μ.

For μ in the open interval,

    g′(μ) = l_X − μ r_X /√(1−μ²).

This follows by bounding a difference quotient with the old and new maximizing splits. Thus for α=t/μ>0 the trace c(α)=tr(L_X−R_X/α) varies continuously and nondecreasingly with α. The right derivative of g at zero is ||A||* by the same quotient argument and X(0)=0. Its left derivative at one is exactly γ from the short criterion. Indeed, maximizing g(μ)−h μ at μ=1 occurs exactly for h≤g′₋(1) by concavity. Equality with tr H−h holds exactly for h≤γ by the polar argument of the main note, which works at every radius. These arguments avoid differentiation of singular matrix square roots at the endpoints.

Suppose γ<h<||A||*. At any maximizing split of the distance formula one has r_X>0, else X=P and equality with the reverse triangle bound would contradict γ<h. Define μ=(l_X−h)/f(h) and t=r_X/f(h). Both are positive. Take any primal minimizer B. Stack

    Z₁=[A−B; √X],      Z₂=R_X,      Z=[Z₁;Z₂].

The residual norm equals ||Z||*. The chain

    ||Z||* ≥ μ ||Z₁||* + t ||Z₂||* ≥ μ(l_X−h)+t r_X = f(h)

must be tight at both steps. Choosing polar contractions Wᵢ for Zᵢ, equality in the first step says [μW₁;tW₂] is isometric on ran |Z| and maps |Z| to Z. Since both weights are positive and their squared sum is one, each Wᵢ is isometric on ran |Z|. Consequently |Z₁|=μ|Z| and |Z₂|=t|Z|. Equality in the triangle bound for [A;√X] forces the same polar contraction to norm [B;0] and Z₁, so

    |B|=C=L_X−(μ/t) R_X ≥0,     tr C=h.

In particular L_X has trivial kernel. Any null vector of L_X is also killed by R_X and would be in ker H. Thus the optimizer is necessarily B=A L_X⁻¹ C, with √X L_X⁻¹ C=0. This derivation obtains feasibility and reconstruction from existence and equality alone, without a differential optimality condition on a singular cone. It also recovers uniqueness in the strict regime. The remaining radii follow from the short formula or the immediate solution B=A.

## Strictness and the exact initial plateau

Let a=||A||*>0. For γ<h<a the maximizing cap μ is unique. The function c(α) is strictly increasing on the part where γ<c(α)<a. Thus f is differentiable and strictly convex on γ<h<a, with f′(h)=−μ. If γ<a then no finite α>0 has c(α)=a.

Here is a useful exact characterization of the possible plateau at γ. Write 𝒩=ker T and let the symbol ⊥ refer to restriction to 𝒩⊥. There exists μ<1 for which g(μ)−μγ=f(γ) if and only if 𝒩 reduces D. In that case the maximizing caps at h=γ are exactly

    μ∈[μ₀,1],          μ₀=||A⊥ H⊥⁻¹||₂<1.

Take μ₀=0 for an empty complementary space. If 0<μ₀<1, the corresponding c(α)=γ plateau is 0<α≤√(1−μ₀²)/μ₀. If μ₀=0 and 𝒩 reduces D then γ=a and c is constant.

**Proof.** Suppose some h≥0 admits two distinct maximizing caps. For each of them choose a contraction W attaining the capped support. Fix one primal minimizer B and let Z=[A−B;T]. Equality in

    〈W,M〉−μh = 〈W,Z〉 + 〈Wtop,B〉 − μh ≤ ||Z||*

forces W to norm Z and 〈Wtop,B〉=μh. The larger cap is positive, so ||B||*=h. Write U_B and U_Z for the partial polar isometries of B and Z. On ran |Z| one has W=U_Z. On ran |B| one has Wtop=μ U_B and Wtop* U_B=μ I there, by norm equality for Wtop/μ. At μ=0 both identities follow from Wtop=0. Consequently, for x∈ran |B| and y∈ran |Z|,

    〈U_B x,(U_Z)top y〉 = μ〈x,y〉.

The identity holds for both caps. Over the complex field it holds as a complex equality by the vector identities above. Hence ran |B| and ran |Z| are orthogonal, and their sum is the whole reduced domain because ker B∩ker Z⊆ker M={0}.

For the smaller cap, ||Wtop||₂<1 forces the bottom of W to be injective on ran |Z|. As T=Wbottom |Z|, this gives 𝒩=ker |Z|=ran |B|. It follows that B=AΠ_𝒩 and the output spaces A 𝒩 and A 𝒩⊥ are orthogonal by the same pairing identity. Hence 𝒩 reduces D, and h=||B||*=tr D|𝒩=γ. This proves uniqueness of the cap throughout the strict regime. It also excludes a finite-α plateau at a>γ because μ=0 already maximizes for h=a. A repeated intermediate value of c would give two maximizing caps at that radius by concavity of g. Finally the unique interior maximizer varies continuously with h by compactness, and g′(μ)=h prevents two distinct interior radii from having the same cap. Taking the derivative of the maximum gives f′(h)=−μ, which is strictly increasing.

Conversely, if 𝒩 reduces D then H=D|𝒩 ⊕ H⊥. At h=γ the optimizer B=AΠ_𝒩 leaves residual Z=MΠ_(𝒩⊥). A norming W for this residual must agree on 𝒩⊥ with M⊥ H⊥⁻¹, forcing μ≥μ₀. For every such cap, use that fixed isometry on 𝒩⊥ and μ times the polar factor of M|𝒩 on 𝒩. The two output spaces are orthogonal even after projection to the top rows. This contraction satisfies the cap and attains equality. The strict inequality μ₀<1 follows from injectivity of T on 𝒩⊥. In particular μ=1 always maximizes at h=γ. The preceding two-cap argument therefore proves necessity as well. This includes 𝒩=0, where γ=0.

