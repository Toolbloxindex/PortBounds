# Transfer to new two-port measurements

Can we give a rigorous answer when simpler sensitivity bounds and a search for conflicting models both fail? This tests the same decision rule on **new files**, without changing the model, load, threshold, budgets or solver.

## Files

* All remaining members of five [KYOCERA AVX archives](../Reciprocal/sources.csv) after excluding the ten lowest hashes per archive used by the earlier study, or every member if fewer than ten. Exclude numerical duplicates of any earlier or new trace before sampling. The same part family can appear on both sides.
* All 15 Touchstone members from Felix Schmidt and colleagues, [water-saturated clays](https://doi.org/10.5281/zenodo.15473270).
* The twelve two-port Touchstone files from Luca Lucci and Luis Pessoa, [memristor RF measurements and references](https://doi.org/10.5281/zenodo.20186567). Nine device sweeps come from only two devices. Three reference sweeps are analyzed separately in the tables.

Archive contents are pinned in [inputs.csv](transfer/inputs.csv). Before freezing, only the published file inventory, metadata, option lines and checksums of the new files were used. No new response matrices or performance labels entered design. The two laboratory collections are tests of transport outside the original vendor, with different physical purposes. The 10 dB line is an illustrative decision threshold in all three sources. There is no suggestion that a clay specimen or a switch must meet that specification.

Use all positive-frequency rows, up to 401 per file by the original evenly spaced integer index rule including both endpoints. Count every file, including unsupported, duplicate and unscored. Retain the published vendor ingestion path for its quoted thousands separators. Laboratory data use a strict one-row Touchstone 1.x reader. Cross-check both numerical inputs on every selected hard row. SHA-256 on the full positive-frequency sweep and complex binary64 data defines duplicate identity.

## Same decision

Fix the spectral norm tolerance to 0.01 or 0.05, real loads of 25, 50 and 100 Ω and equal real references of 50 Ω. The target is reflected power no more than 0.1. Use the same frequency-local passive reciprocal two-port model and no interpolation. Every sampled frequency has six dependent decisions. See [derivation](RF_FEEDBACK.md).

1. Run the existing feasibility check and closed-form outer disk, followed by all four opposite-witness searches on their open cases. Count numerical feasibility boundary cases separately as unresolved with no resolution credit. Any strictly feasible decision still open enters the challenge set. Never infer that a failure of a search proves stability.
2. On these remaining cases run the previous stronger family of scalar disks and supporting planes, the two-contraction bound when applicable, and direct constrained local optimization. Run the frozen feedback solver independently of these outcomes. Check every non-open proposal by both the rational and integer interval implementations, the original binary64 representation, and a radius envelope of ±10⁻¹¹ around the decimal instance. Only proofs passing all these checks qualify. Compare also to a general-purpose semidefinite solver on the same transform. An answer from either numerical optimizer requires exact verification. No solver speed or exclusivity criterion.
3. For each of the six scenarios in each collection, take the bottom five deterministic hashes in each available category of initially clear, initially short and already found conflicting cases. Recompute these with the feedback solver and replay both verifiers. Any disagreement, including a failed control, blocks adoption. Also exercise malformed inputs and tampered evidence. The initial count uses numerical margins. Only the exact replay yields a proof.

## Locked decision

The primary result is a **technical decision on the proof tool**. It requires all of the following.

* At least 60 challenge decisions from at least 12 distinct files across at least two source families. AVX archives are separate families, each laboratory dataset counts once. If fewer, mark the result inconclusive.
* Resolve at least 90% of these decisions with exact certificates, including at least 20 additional stable decisions beyond the stronger prior scalar bounds and the two-contraction bound, spanning at least five distinct files across two families.
* Every input file accounted for, no unexpected omission, no invalid accepted proof, no conflicting labels, at least 100 successful control replays and at least 95% of the nonduplicate input files scored.

Failure to meet any performance requirement with adequate cases stops the transfer claim. An implementation failure must be disclosed and cannot be fixed silently. An unexpected missing file, archive change or computing interruption pauses evaluation.

Report each collection, family, scenario, file and challenge decision, as well as the fraction of all sampled decisions for which the new proof changes what can be asserted. The stronger external transport claim requires at least one additional stable certificate on each laboratory collection and at least three distinct laboratory files between them. The filter study alone cannot satisfy that claim. Report whether new stable points extend a sampled run of the same stable label in the previous screen. A neighbor is the previous or next sampled frequency in the same file and scenario. An isolated sampled point does not establish a continuous band. No independent-frequency confidence intervals, field prevalence estimates, or certified instrument uncertainties.

## Limits

Local CPU, single numerical thread, no accelerator. Limit the main calculation to 1,770 process seconds, two hours elapsed and 1.35 GiB per process. The exact replay and small controls have a separate allowance of 300 process seconds. No network during scoring. The pinned inputs can be downloaded separately. Measurement arrays and vendor-specific proofs remain local.
