# What the feedback experiment can establish

The [pilot plan](../plans/reciprocal-disks/plan.json) predates the search implementation. This operational note fixes added controls before fitting any of the 213 cases. The previous pilot's 49 files remain development data, with dependence between frequencies, budgets, and loads. New manufacturer records and the separate measurements remain outside this run.

## Denominators and fixed decisions

* Regenerate all 99,582 previous decisions across 16,597 positive-frequency inputs, including the four old searches and every unavailable or unresolved label. The primary set consists of **all 213** rows left undecided by the union after the old reciprocity screen. No missing-row substitutions. The exact mask counts are 9, 26, 3, 12, 44 and 119 in order of increasing load, then increasing budget within a load.
* For each of six load/budget pairs, take 20 previously witnessed disagreements, 12 previously certified clear and 12 previously certified short. Order within each stratum by the SHA-256 of a fixed salt, parameter index, label key and original row offset. These 264 regression checks receive no credit in the primary numerator. Any contradictory resolved result blocks adoption.
* Also run the stronger prior scalar passivity disks and supporting-plane tests on every target, and compare to four deterministic starts of a direct SLSQP search in the original coordinates. The latter must produce two strict rational witnesses to earn credit. The older analytic scalar comparison is numerical. Where the source matrix itself is contractive also compute the improved two-contraction Lipschitz bound in exact arithmetic. Count the stable labels beyond each screen and measure runtime separately.
* Take the supplied two-port data in order S11, S12, S21, S22 after parsing the file's column convention. Only the numerical S matrices enter this deterministic problem. The original software parser remains the selection criterion. To make the proof portable, calculate 10^(dB/20) and the phase at 64 decimal digits and round real and imaginary parts half-even at 14 decimal places. Check a Frobenius difference of at most 10⁻¹¹ against the original binary64 values and recompute each primary verdict using the same evidence at those original values. Additionally test the stricter error budget for anchors and looser budget for disks separated by 10⁻¹¹ each way. Report that stronger roundoff test separately.
* The 10 dB threshold is exactly 1/10 in squared reflection. A passing reflection is called clear. A failing value is called short. Both means two admissible models give opposite answers. Open includes missing proof and numerical difficulty. Exact equality counts as passing in the application, but a strict certificate can leave it open. An infeasible sample cannot be assigned a clear or short label.
* A strict feasible point and a finite covering certificate, or two strict admissible points, are required. No optimizer success flag, approximate margin or failed search suffices. Primary resolutions require the rational checker, a separately coded integer dyadic check and original-value replay. A nonanswer on a known case is recorded as such. Also retain counts of how many answers were stable beyond the earlier *stronger* analytic controls. No frequency independence, calibration confidence or speedup claim.
* A technical pass needs 171 of 213 or more, at least 20 additional stable decisions beyond the earlier reciprocity screen, at least one exact real-input stable certificate, no contrary controls and no unresolved logical error. If it passes, freeze a new confirmation cohort and test whether the user-facing decision improves. It would be premature to claim a useful measurement policy from this pilot.

## Reproduction

Run in a separate private checkout. The command with --lock is for first execution only. The supplied protocol and recorded results are immutable during --check. Privately regenerated numerical inputs and proofs go under disks/cache, a locally ignored path.

~~~text
python -B disks/tests.py
python -B disks/pilot.py --cache Reciprocal/cache --check
python -B -S disks/replay.py --require-private
~~~

The frozen original scripts and their independent replays are preserved. No raw manufacturer file, derived S matrix or manufacturer witness is redistributed. The small public examples retain the [CC BY 4.0 source and change record](../Reciprocal/certificates.json).
