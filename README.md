# PortBounds

**How much measurement error would change a pass into a fail?**

A two-port scattering matrix describes how incident waves generate outgoing waves at a single frequency. At a fixed real load, a common decision compares the reflection at the input with a specified limit. A repair can make a measured matrix reciprocal and passive, yet another equally plausible matrix can give the opposite answer.

This private working package asks for evidence on both sides. A lower bound rules out a reversal below a stated radius. Two explicit matrices bound the radius from above. Read [the measurement problem](Reciprocal/BALL.md) and [the reproducible data notes](Reciprocal/README.md).

| Measured frequency | Load | Radius where both outcomes first become possible | Two admissible return losses |
| --- | ---: | ---: | ---: |
| 215.75 GHz | 25 Ω | 0.029734 to 0.029800 | 9.121 and 10.971 dB |
| 186.75 GHz | 100 Ω | 0.023850 to 0.023860 | 9.228 and 10.855 dB |

The examples use a 10 dB threshold, individual [through measurements by Ausden and colleagues](https://doi.org/10.5281/zenodo.22658069) and the spectral norm of an error in dimensionless scattering coefficients. Both matched 50 Ω controls clear. These two examples were selected for contrast. The repeatability scale has no stated coverage probability. A single-frequency contraction has no guarantee of realizability across a frequency band.

## Reproduce the two examples

From this directory use Python 3.12 with assertions enabled. These commands need only the standard library.

~~~sh
python -B Reciprocal/check_certificates.py
python -B Reciprocal/exact_check.py
python -B Reciprocal/decimal_projection.py
~~~

For your own measured point or another load, the [diagnostic](Reciprocal/README.md) also uses NumPy. Its answer is numerical. The two example certificates are checked separately using rational inequalities. A failed search leaves the question open.

## Why include a general matrix theorem?

For a two-port at one frequency, the closest symmetric contraction in operator norm can jump under an arbitrarily small change in the skew component. [The proof](Reciprocal/LIMITS.md) gives the whole set of limits and an explicit pair of paths. A different objective such as Frobenius distance can be continuous. The operation has an exact [two-column representation](Reciprocal/TWO_COLUMNS.md) over the reals. This suggests a separate question with any number of columns.

* [Uniqueness, fixed-rank limits and directional selection](RowProjection/THEOREMS.md) include a test using a Schur complement and an example where *no* unique optimum approaches along rank-one perturbations.
* [A distance formula from a split Gram matrix](RowProjection/SPLIT.md) gives two proofs, a reconstruction and an explicit noncommuting example.
* [An independent numerical comparison](RowProjection/results/sweep.json) checks 158 real and complex cases, with primal and dual bounds computed without the classification test. Run it with Python and NumPy.

~~~sh
python -B -S RowProjection/exact.py
python -B -S RowProjection/exact_split.py
python -B -S RowProjection/interior.py
python -B RowProjection/trial.py --check
python -B RowProjection/check_split.py --check
~~~

The first three checks use only the standard library. The numerical tests also require NumPy, SciPy and psutil. The [fresh challenge](RowProjection/results/split.json) used 96 additional cases, including 54 with a rank-deficient top and six with a shared nullspace. Each bound intersected the independent interval to within tolerance. The largest relative spread across the bounds and transformed inputs was 1.91 × 10⁻⁹ or less. The [initial development attempt](RowProjection/results/development.json) missed by as much as 0.2515. The final implementation was slower than the direct method on the fresh batch.

The [internal review](RowProjection/review/ROW_REVIEW.md) contains a separate proof of the split and covers singular directions and continuous selections. An [exact rational example](RowProjection/INTERIOR.md) forces a noncommuting split in the interior on its support. The second application under study is [a family of disks that can exclude an entire decision threshold](disks/RF_FEEDBACK.md). Run `python -B -S disks/rf_feedback.py` for two rational controls. The application experiment in [the locked plan](plans/reciprocal-disks/plan.json) is separate from the mathematics.

The larger theorem has no direct multiport interpretation from the two-dimensional mapping. Classical ingredients include [shorted operators](https://epubs.siam.org/doi/abs/10.1137/0120053) and [nuclear norm equality and common polar factors](https://arxiv.org/abs/2205.08442). The work is a private research draft. Priority, external mathematical review and field usefulness remain open.

## What failed

A prospective comparison across 49 manufacturer files gave fewer ambiguity witnesses for the constructive search than for projected gradient. Longer search found still more. We retain the adverse evidence and the limits of the sensitivity study in [the evidence notes](Reciprocal/EVIDENCE.md). Neither a large number of related frequencies nor a simulated error budget is a count of independent real failures.

## Reuse

Licensed numerical excerpts retain their own attribution in [the certificates](Reciprocal/certificates.json). No raw manufacturer library is included. This private project includes no grant to publish or redistribute other materials.
