# Singular top blocks along a fixed ray

Independent addendum to the private row-projection note, 21 December 2026. All vector spaces are finite dimensional over either ℝ or ℂ. The scalar product is the real part of the trace pairing. The error and the budget use the nuclear norm. This text uses the general note's support reduction, short criterion and full-column-rank theorem.

## Statement

Let ||A||*>1 and consider a fixed lower row direction F. For ε>0 restrict the column domain to the joint row space of [A;F]. Choose orthogonal or unitary coordinates on the domain and on each output space separately. Project the top output onto ran A, which preserves all minimizers. In the reduced coordinates the data are

    Mε = [ D    0  ]
         [ εG  εH₀ ]
         [ εR   0  ].

Here D=|A| restricted to the active columns is r×r positive definite. The number ℓ of remaining columns is the dimension of the joint row space minus r. The restriction of F to those columns is injective, so by choosing bottom output coordinates along its polar range we may take H₀ positive definite of order ℓ. Thus G describes the component of F on the active domain which lands in the output range of the inactive domain. R is the remaining part, with rank equal to rank F−ℓ. If ℓ=0 the full-column-rank theorem already applies. We assume ℓ>0 in this proof.

Put d=tr D−1, 𝓔={0≤E≤D, tr E=d}, and

    φ_R(E)=tr(R E† R*) if ker E⊆ker R,   +∞ otherwise.

Then the minimum residual nuclear norm fε for a top block B of nuclear norm at most one satisfies

    fε = d + ε tr H₀
             + ε²/2 [ tr(G D⁻¹ G*) + min_{E∈𝓔} φ_R(E) ] + o(ε²).

For a two-sided ray use |ε| in the linear term. The full set of limits of optimal top blocks is

    { [D−E,0] : E minimizes φ_R over 𝓔 }.

When R is zero every E in 𝓔 is a minimizer. Otherwise the full-column-rank theorem on (D,R) describes this set. Only the perpendicular part R acts on E in the second variation. Replacing R by the entire active part of F generally gives the wrong coefficient.

## Lower bound

Take a convergent sequence of optimal top blocks. Its limit is [C,0] for C=D−E₀ with E₀∈𝓔, by compactness, continuity and the zero-bottom solution. Write

    K=G D⁻¹,   P=(I+ε²K*K)⁻¹ᐟ²,   P'=(I+ε²KK*)⁻¹ᐟ²,
    S=(I−ε²Y*Y)¹ᐟ²,

where Y has the dimensions of R and is fixed before ε decreases to zero. For small ε form

    L = [ P S       −εK* P' ]
        [ ε K P S      P'   ]
        [ ε Y          0    ].

Its columns are orthonormal. The matrix U=[P,−εK* P'] is a coisometry since the first two blocks with S=I form a square unitary matrix if the last block row is omitted. Pairing L with Mε gives

    tr D + ε tr H₀
       + ε²/2 [tr(G D⁻¹ G*) − tr(Y D Y*) + 2〈Y,R〉] + O(ε³).

Indeed the G term contributes ε² tr(K*G), and the top term subtracts ε² tr(K*K D)/2. The top block of L equals U+[P(S−I),0]. Its pairing with the optimal Bε is at most

    1 − ε²/2 tr(Y C Y*) + o(ε²).

Subtract and take the supremum over fixed Y using the variational representation of φ_R. The lower quadratic coefficient is at least [tr(G D⁻¹ G*)+φ_R(E₀)]/2. This applies to every convergent subsequence.

## Upper bound

First fix E∈𝓔 positive definite, C=D−E. Use Y=R E⁻¹ and Bε=C U. This is feasible because U U*=I and tr C=1. The previous pairing calculation now holds with equality to second order because 〈U,C U〉=tr C. The residual Z=Mε−[Bε;0] satisfies

    Z = L Jε + O(ε²),      Jε = [ E      ε C K* ]
                                 [ ε K C   ε H₀  ].

In the lower-left block the first order is ε K(E+C)=εG, and the last row gives εYE=εR. The top-right block is ε C K* to first order. For fixed E>0 the Hermitian Jε is positive definite with λmin(Jε)≥c ε for some c>0. Indeed factor out diag(I,√ε I) on the two sides. The remaining matrix tends to diag(E,H₀)>0.

For any isometry L and Hermitian J≥λI>0 one has

    0 ≤ ||Z||*−〈L,Z〉 ≤ ||Z−LJ||F²/(2λ).

To prove the upper inequality take a contraction W attaining the dual value of Z. The identity

    I−Re(W*L) = ((W−L)*(W−L) + I−W*W)/2

uses Re for the Hermitian part. Thus 〈W−L,LJ〉≤−λ||W−L||F²/2. Cauchy–Schwarz on the remaining error and scalar maximization yield the displayed bound. Applied here the additional cost is O(ε³). This proves the matching quadratic coefficient for fixed E>0.

If E is singular with finite φ_R, approximate it by Eη=(1−η)E+η dD/tr D. This has trace d, is positive definite and remains below D. By the variational formula and Eη≥(1−η)E,

    φ_R(Eη) ≤ φ_R(E)/(1−η).

Lower semicontinuity gives convergence. Take the small-ε upper limit for each fixed η first, then let η decrease to zero. This proves the expansion and the outer inclusion for the cluster set.

## Attainment of every allowed limit

Write Z for an orthonormal basis of ker R. A full-column basis of the kernel of the entire lower block is

    Z̃=[ Z ; −H₀⁻¹ G Z ].

Let Hε=|Mε|, which is positive definite for ε>0. The short from the note equals

    Hε Z̃ (Z̃* Hε Z̃)⁻¹ Z̃* Hε.

At the limit Hε→diag(D,0). The middle compression tends to Z* D Z>0. If the kernel is zero use the zero short. Otherwise the short converges to the zero extension of D Z(Z* D Z)⁻¹ Z* D, exactly the short for the active ray (D,R). The trace criterion is therefore identical.

For limiting trace greater than one the moving-frame construction in the note applies. The frames can be obtained by orthonormalizing Hε Z̃. To justify convergence of top optimizers, the polar matrices Wε obey Wε Hε=Mε and have unit operator norm. On the active domain their limit is the top embedding because D is invertible there. No convergence on the inactive domain is needed. When the limiting trace is one, the optimizer of the second variation is unique by the equality argument in the note. For trace less than one the same conclusion follows from its positive multiplier argument applied to R. Compactness supplies the unique limit in both cases. If R=0 the limiting short is the full active D of trace greater than one and the first case applies. This proves all assertions.

## Minimal diagnostic example

Take r=ℓ=1, D=a>1, G=α real, H₀=β>0 and no perpendicular rows. The formula gives fε=(a−1)+εβ+ε² α²/(2a)+o(ε²). Keeping the inactive column of B at zero instead gives quadratic coefficient α²/(2(a−1)). The missing choice is a first-order off-domain entry of B of size −εα/a. The scalar example explains why simply dropping the inactive columns or using the whole active restriction of F in φ is unsafe.
