# Local continuity of selectors at arbitrary lower blocks

Private extension, 21 December 2026. Use Theorem 1 and its notation for the nuclear-norm fitting problem with a unit budget. The input pair is (A,T). A rule assigns one optimal B to each pair. The question is whether any rule can be continuous at the specified pair, allowing the two blocks to vary independently in fixed ambient dimensions. Assume at least one lower output, with the same statement for zero lower outputs by treating T as full row rank.

**Criterion.** Some such rule is continuous at the pair if and only if either the solution is unique or T has full row rank. At a nonunique pair with deficient row rank, every rule already fails with A fixed and along the collection of single-ray perturbations increasing rank T by one. At a nonunique pair with full row rank, a continuous rule can be defined on an open neighborhood, even if M has deficient column rank.

### Sufficiency

At a unique solution, compactness and continuity force every sequence of nearby minimizers to converge to the unique answer. At a nonunique solution Theorem 1 gives γ>1 and q≥2. Write H=|M| on the full ambient column domain, possibly singular. Let Z be an orthonormal frame for ker T within ran M*. For nearby data with T′ of full row rank put

    Z′ = [I−(T′)* (T′(T′)*)⁻¹ T′] Z,
    H′ = |M′|,           J′ = (Z′)* H′ Z′.

Then Z′→Z and J′ stays positive definite. The candidate short and its trace are

    G′ = H′ Z′ (J′)⁻¹ (Z′)* H′,         γ′=tr G′.

They vary continuously, and γ′>1 nearby. This G′ need not be the full short when further active column directions appear. It still satisfies 0≤G′≤H′ by inserting the orthogonal projection onto ran((H′)¹ᐟ² Z′) between two copies of (H′)¹ᐟ². If M′=W′H′ is a partial polar decomposition then W′G′=M′Z′(J′)⁻¹(Z′)*H′ has zero bottom block. The top block of W′G′/γ′ therefore attains the reverse triangle bound by positive splitting. This formula is continuous without asking for continuity of W′ on new column directions. Outside this neighborhood any optimal rule completes the definition.

### Necessity

Suppose there is a nonunique solution and rank T is below the number of lower rows. Choose a lower output direction orthogonal to ran T and put it last by an isometry, leaving a final zero row. Work on the fixed reduced domain ran M* of dimension N. In the following formulas M=WH, H>0 and W is isometric with the unused row omitted. Change only that row to εv*, with any v in the reduced domain outside ran T*. This increases the lower rank by one and preserves the joint column support.

If a common limit existed along all such rays then Theorem 1 would give its embedded form WC for some 0≤C≤G, tr C=1, with G the original short. Write R=H−C. For comparison fix any other 0≤C′≤G with tr C′=1 and R′=H−C′>0. Such comparators include C′=G/γ because R′≥(1−1/γ)H. Keeping WC′ as a candidate, the perturbed distance is bounded above by

    tr √((R′)²+ε²vv*) = tr H−1 + (ε²/2) v*(R′)⁻¹v + o(ε²).

For a lower bound pair the optimal moving residual with the isometry

    [ W (I−ε²yy*)¹ᐟ² ]
    [        ε y*      ]

for any fixed y and small ε. Before dividing by ε², the constant term is at least tr H−1 because ||Bε||*≤1. Since the unperturbed rows of the moving residual tend to WR, the remaining terms, divided by ε²/2, tend to

    2 Re(y*v) − y*R y.

This is the same directional support calculation as in Theorem 3 and uses no derivative of Bε. Comparing bounds gives

    2 Re(y*v) − y*R y ≤ v*(R′)⁻¹v

for every y, every such R′ and every v outside ran T*. That subspace is proper because q≥2. Both sides are continuous for fixed y and R′, so the inequality holds for all v on the reduced domain. Taking the supremum over y now forces R>0 and R⁻¹≤(R′)⁻¹. Positive inverse order yields R≥R′, hence equality from the common trace. This cannot hold for all R′. Indeed C′=G/γ permits perturbation of either sign by a small, nonzero traceless Hermitian matrix supported on ran G, preserving 0≤C′≤G and R′>0. This proves the claimed obstruction.

### Scope

The conclusion distinguishes the existence of a continuous choice at one point from the continuity of the entire metric projection. At a unique point, every rule is continuous there and may fail arbitrarily close by. At a nonunique point with full row rank, the displayed rule works throughout a neighborhood. At a nonunique point with deficient row rank, the obstruction allows the direction v to vary. It does not assert failure along each individual fixed ray.
