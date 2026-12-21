# Numerical evidence and limits

## 1. Operator-norm projection

The four cases in [RECIPROCAL.md](RECIPROCAL.md) follow from explicit primal and dual arguments. Computation checks the implementation. A deterministic 14,000-matrix synthetic test exercised 8,708, 2,073, 135 and 3,084 samples in cases 1 to 4, respectively. Maximum discrepancy between predicted and recomputed distance was 4.45×10⁻¹⁵ or less. Port reversal and unitary-congruence distances agreed to 10⁻⁸. For general nonsymmetric samples with off-diagonal difference above 10⁻⁶ the largest observed matrix discrepancy after unitary congruence was 5.90×10⁻¹⁰. The matrix itself has no such uniform stability guarantee near symmetric data.

An independent linear-program exchange algorithm in the original matrix coordinates used numerical lower bounds from supporting singular directions and feasible upper bounds from scaled symmetric matrices. In 25 fixed problems, including two in case 3 and the 200 GHz sample, all numerical brackets enclosed the formula within tolerance and had width under 4×10⁻⁶. These LP bounds are floating checks. An exact case-3 certificate for S=(0.9+0.6i)I+0.1J in exact_check.py gives D²=1/50.

The limit formula passed 22,528 pure-skew phase tests, spanning 11 sets of singular values and mixed unitary bases. At ε=10⁻⁷ the worst discrepancy from the limiting matrix was 2.71×10⁻⁹. A separate 96-sample comparison against the decimal implementation agreed to 10⁻¹⁵. The decimal example resolves an input skew of 10⁻⁴⁰. A nonzero perturbation must be representable in the input. Decimal strings avoid losing it on conversion to binary floating point.

Near repeated singular values numerical error can widen an apparent nearest-passive solution set. For b≥1 the exact conditions imply |w−1|²≤(a−b)(a+b−2)/b by expanding |w−b|². Simulated equality at a=b=1.37 produced apparent movement of 2.58×10⁻⁸ after floating SVD. The eight observed nearly repeated development samples were clear of the threshold by a direct bound using this radius and the conservative factor 1/(1−|g|)². No near-repeat ambiguity is credited.

## 2. Exploratory and failed controls

The first diagnostic considered **all closest passive samples without a reciprocity constraint**. For 417 symmetric [Johanson](https://www.johansontechnology.com/tech-notes/s-parameter-measurements/) development files, 177,258 of 311,979 eligible positive frequencies exceeded unit spectral norm by more than 10⁻¹⁰. Only 7,586 load decisions changed across simple pointwise rescaling versus clipping, while 33,145 could change across all equally close passive choices. Of those, 33,137 also changed across the directional cluster set of closest reciprocal matrices. Eight required an interior point. At 50 Ω, 8,014 were directional, of which 189 were at most 1% above unit norm. Large violations and hypothetical skew directions cannot be interpreted as measured perturbations.

| Fresh group | Positive samples | Norm above one | Ambiguous load decisions | Hidden by scale/clip agreement |
|---|---:|---:|---:|---:|
| 20 main on-wafer files | 7,060 | 0 | 0 | 0 |
| 101 through repeats | 35,441 | 15,388 | 3,833 | 2,855 |
| 24 Johanson series fixtures | 480,024 | 857 | 5 | 4 |
| 14 NIST Calnet traces | 177,800 | 12,847 | 2 | 0 |

All three loads are counted for each violating sample. Only the repeated-through subgroup met the original gate. The fresh manufacturer group involved only one problematic file, and the [NIST Calnet](https://doi.org/10.18434/mds2-3404) calibration traces contributed no hidden label changes. A stronger control using 64 angular probes per disk plus endpoints, intersections and single-disk sufficiency tests missed just one through ambiguity and left six stable decisions unresolved. Agreement of the exact result with a small grid most of the time limits the operational advantage.

The 101 repeat files are five through devices, with 10 or 11 relandings per port. Their 3,833 ambiguous decisions were restricted to mismatched loads. The median witness separation was 0.269 dB versus a median raw repeat range of 0.106 dB. The witness separation exceeded the raw repeat range in 3,155 cases. This compares two equally near mathematical corrections with the empirical spread. It is not a measurement uncertainty estimate. In particular, the unrestricted witnesses need not preserve reciprocity. Symmetrize-first analysis retained 3,773 earlier ambiguities and created nine different ones. Joint nearest reciprocal correction on the original nonsymmetric measurements is unique.

Exploratory reciprocal controls combined both scale and SVD clipping, before or after averaging. On the repeats the best of these missed 225 feasible cases at an absolute 0.01 operator-error tolerance. A stronger singular-direction construction designed during this study missed only one. Neither missed a 0.01 case in the new manufacturer panel, main on-wafer panel or NIST panel. There is no demonstrated case for bulk replacement of conventional correction tools.

## 3. Port-1 budget, port-2 labels

At each of 1,765 band/frequency combinations, the largest operator distance between any two relandings at port 1 set the common budget around each of ten separate records from port-2 relandings. The measurements are dependent across ports, frequencies and devices. This diameter contained 78,818 of 79,425 port-2 pair distances but all port-2 differences at only 1,380 of 1,765 frequencies. In the G band just three of 321 frequency groups achieved full containment. The diameter is an illustrative stress radius without a statistical coverage guarantee.

Fifty-one of 17,650 matrices failed the compatibility test, affecting 153 load decisions. Of the 52,797 feasible decisions, the unrestricted scalar disk settled 28,412. Correctly reducing the radius for reciprocity settled another 682. Fifteen further passivity-weighted disks and a derivative half-space bound added none. That proposed stability enhancement failed its gate.

The original opposite-witness method combined with the four conventional choices proved 22,017 of 23,703 open decisions ambiguous. A short projected-gradient baseline alone found 22,814. A longer projected search found 23,288. Combining all methods proved 23,515 ambiguous and left 188 unresolved. No matched 50 Ω case needed an opposite-witness search. The only useful conclusion is that the chosen perturbation radius can admit opposite labels on mismatched loads for these measurements.

## 4. Prospective manufacturer transfer

The intended interlaboratory comparison stopped before examining any response values. Its [associated paper](https://research.chalmers.se/publication/545135/file/545135_Fulltext.pdf#page=8) says the impedances were not computed and 50 Ω renormalization was not applied. The remaining transfer was precommitted using [KYOCERA AVX public RF libraries](https://www.kyocera-avx.com/design-tools/rf-microwave-design-tools/), selecting up to ten members per archive by a fixed digest order. All 49 selected members had real 50 Ω headers and parsed successfully. Up to 401 positive samples per response gave 16,597 frequency records. Three loads and two illustrative budgets gave 99,582 dependent decisions. No underlying hardware error is inferred.

| Budget | Load | All clear | All short | Incompatible | Open | Pairs found by union | Still open |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 25 Ω | 2,940 | 10,853 | 2,345 | 459 | 450 | 9 |
| 0.01 | 50 Ω | 5,875 | 8,270 | 2,345 | 107 | 104 | 3 |
| 0.01 | 100 Ω | 3,654 | 10,024 | 2,345 | 574 | 530 | 44 |
| 0.05 | 25 Ω | 2,618 | 10,404 | 511 | 3,064 | 3,038 | 26 |
| 0.05 | 50 Ω | 6,537 | 8,858 | 511 | 691 | 679 | 12 |
| 0.05 | 100 Ω | 2,917 | 9,661 | 511 | 3,508 | 3,389 | 119 |

A common screen consumed about 0.39 CPU seconds. Six of 8,403 open decisions were near the nominal threshold and abstained from search. The table below counts all open decisions in the denominator. One warm-up and three cyclically rotated runs measured search time on a single local CPU thread. Returned pairs were verified separately with SVD and direct terminated response. The constructive routine also validates trial completions internally, which is included in its time. Local clock resolution and load limit timing precision.

| Search | Verified pairs | Median CPU ms | Median elapsed ms |
|---|---:|---:|---:|
| Four ordinary corrections | 177 | 78 | 79 |
| Short projected gradient | 7,906 | 47 | 49 |
| Longer projected gradient | 8,108 | 234 | 232 |
| Constructive completion | 7,765 | 109 | 97 |

The constructive search supplied 80 pairs missed by the longer search but missed 423 found by it. It met neither superiority target. Its 7,765 pairs were 95.8% of the longer search yield against a prespecified 99% requirement for the speed tradeoff. The short projected baseline was faster and found more. Retain all methods only when the incremental witnesses are worth the cost.

### Reverse uncertainty thresholds

The non-tied subset open at 0.05 contained 7,260 cases. The reverse procedure found valid lower bounds for every case and finite verified upper bounds for 6,929. Another direct calculation validated lower bounds by either a determinant over the full response circle or the elementary nearest-distance bounds. It recomputed every finite witness using the closed-form eigenvalues of 2×2 Gram matrices. This numerical replay is separate from the rational certificates on the licensed examples.

| Load | Considered | Finite brackets | Width below 10⁻⁴ | Width below 10⁻⁵ |
|---:|---:|---:|---:|---:|
| 25 Ω | 3,064 | 3,037 | 2,688 | 2,338 |
| 50 Ω | 688 | 675 | 539 | 515 |
| 100 Ω | 3,508 | 3,217 | 2,707 | 2,562 |
| Total | 7,260 | 6,929 | 5,934 | 5,415 |

The denominator deliberately focuses on a boundary region. It is not the whole library. A total of 331 cases lacked a verified upper bound within this procedure, and some finite brackets remained wide. The largest observed width exceeded 0.06. The upper calculation held one phase and incident direction fixed, so a failed construction says nothing about whether another candidate exists. No timing or accuracy advantage over a dedicated optimization solver for this reverse problem was established.
