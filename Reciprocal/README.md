# A two-port decision under model error

**A reading can be stable across repeated measurements and still change classification when a reciprocal passive model is required.** The practical question is how much operator-norm error would allow both versions of a return-loss label. This package gives exact algebra for one frequency, a numerical diagnostic for one sample, and two examples with rationally checkable bounds.

All physical examples assume equal real 50 Ω port references. A candidate is a symmetric complex scattering matrix with largest singular value at most one. A 10 dB return-loss threshold and the specific load choices are illustrative. No step establishes a realizable response over a band. The error radii do not represent calibration intervals or unknown physical truth.

## Two precise examples

The calibrated [through measurements of Ausden et al.](https://doi.org/10.5281/zenodo.22658069) include ten relandings at each port for the selected setup. We use the observed port-1 diameter as a stress budget around a separate port-2 reading. This can neither identify systematic bias nor predict the population spread. At both frequencies the 50 Ω matched-load decision clears under every allowed perturbation in that budget.

| Frequency | Load | Smallest radius admitting both labels, bracketed | Observed port-1 diameter | Two admissible return losses |
|---|---:|---:|---:|---:|
| 215.75 GHz | 25 Ω | 0.029734 to 0.029800 | 0.06757431 to 0.06757432 | 9.121 and 10.971 dB |
| 186.75 GHz | 100 Ω | 0.023850 to 0.023860 | 0.05737358 to 0.05737359 | 9.228 and 10.855 dB |

For the first reading a budget of 0.02 forces failure. At 0.03 both labels are possible. Other choices of real loads, measured reference planes or meaningful calibration budgets need their own calculations. The examples were selected after the exploratory analysis for large two-witness separation.

## Offline verification

Use Python 3.12 or later with assertions enabled in this folder. These commands require no third-party packages.

~~~text
python -B check_certificates.py
python -B exact_check.py
python -B decimal_projection.py
~~~

The first checker represents every explicit decimal and all decision inequalities by rational numbers. It validates the two brackets, all forty-five port-1 pair distances per example, three candidate models per example and the matched-load controls. Logarithms are used only for rounded display. To confirm the source rows too, supply [the study's original data.zip](https://zenodo.org/api/records/22658069/files/data.zip/content) with SHA-256 cc60416c8c9f69e49783a8c6d669ccbc6bbeacde9644163f0f6b743a48d7d4cf as an argument to check_certificates.py. No script needs a network connection. The second checker independently validates four ordinary or extremal corrections for a separate, unrestricted 200 GHz example and two exact mathematical cases. The third demonstrates decimal arithmetic near a discontinuity.

The optional numerical tools use NumPy. The independent linear-program exchange comparison also requires SciPy. Tested with Python 3.12.14, NumPy 2.5.5 and SciPy 1.18.1, with numerical libraries limited to one thread.

~~~text
python -B diagnose.py
python -B diagnose.py --budget .02
python -B diagnose.py --load 50
python -B returns_test.py
python -B limit_test.py
python -B reciprocal_test.py
~~~

For your own point use a JSON array with rows [S11,S12] and [S21,S22], each complex value given as [real,imaginary]. These are matrix rows, so the two off-diagonal entries are reversed relative to common Touchstone 2-port text ordering. For example, save this mathematical case in a new file sample.json.

~~~json
[[[-0.325,0],[-0.775,0]],[[-0.775,0],[-0.325,0]]]
~~~

~~~text
python -B diagnose.py --matrix sample.json --load 50 --budget .12
~~~

The diagnostic first checks whether the feasible set is empty. A passing or failing disk certificate covers every eligible matrix under the stated assumptions. When two directly verified witnesses straddle the threshold the diagnostic returns both matrices. Otherwise it can abstain. Optional backward brackets use a 0.10 search limit and loads with reflection magnitude at most 0.34. An omitted bracket does not mean robustness beyond that budget. Floating-point decisions near a boundary warrant the exact or high-precision treatment illustrated here.

## What is established

* [The projection theorem](RECIPROCAL.md) gives a four-case nearest symmetric contraction for a complex 2×2 matrix in operator norm. A nonsymmetric input has a unique minimizer.
* [The limiting set](LIMITS.md) describes the orientation dependence of the nearest reciprocal matrix. An arbitrarily small phase change of the skew perturbation can change the selected matrix by a finite amount. This specific operator criterion differs from continuous Frobenius projection.
* [The real two-column analogue](TWO_COLUMNS.md) describes the role of the rank of perturbations in rows required to vanish. It uses nuclear distance throughout.
* [The measurement calculation](BALL.md) explains the reciprocal reflection disk, the second parameter needed for a passive witness, and the lower-bound determinant used by the rational checker.
* [The numerical audit](EVIDENCE.md) records failed transfer gates, competitors, verification, sensitivity and timing. [Related work](RELATED.md) narrows the claim. Priority is unestablished.

**The constructive search lost its standalone comparison against a strong practical search.** The value supported here is the conditional envelope and independently checkable backward brackets. It would be unjustified to claim that the chosen norm improves hardware predictions or that these tests should replace calibration, rational fitting or passivity checks over a band.

## Attribution

The measured rows in certificates.json and example.json are excerpts from the [data record](https://doi.org/10.5281/zenodo.22658069) by Liam Ausden, Nick Ridler, Andrej Rumiantsev, Jon Martens and Xiaobang Shang, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The excerpts select two port groups and specific frequencies. Some numerical entries are arranged as matrices. New candidate matrices, calculations and explanations were added. There is no endorsement by the authors. No raw manufacturer library is included.
