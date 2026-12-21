# Which decisions required a proof?

**Use the full method for borderline cases.** The counts below come from new files identified before response decoding. There was a technical success in all 723 hard cases. An additional utility requirement for two different laboratory collections failed.

[Protocol](TRANSFER.md) · [Decision record](../plans/port-transfer/plan.lock.json) · [Code hashes](transfer/manifest.json) · [Detailed results](transfer/results.json) · [Cost](transfer/cost.json)

## Follow one decision

The measured scattering matrix need not itself be reciprocal or passive. At a single frequency we consider every complex symmetric matrix within an absolute spectral distance of 0.01 or 0.05 whose largest singular value is at most one. Test whether the fraction of input power reflected back is at most 0.1. Terminate port 2 by 25, 50 or 100 Ω with both references at 50 Ω. No switch, filter or clay sample in the study has been assigned this requirement by its provider. It is an illustrative sensitivity test.

1. **Start cheaply.** Of 246,816 decisions a numerical feasibility screen flagged 34,785 as incompatible. A reciprocal outer disk settled 38,559 passes and 149,551 failures. Four searches found 23,198 pairs of conflicting models. These first-pass totals are numerical. We did not generate full exact certificates for every initial answer.
2. **Examine the remaining 723.** There were 389 universal passes, 26 universal failures and 308 verified conflicting pairs. Every one passed a rational checker, an independent integer checker, a second conversion using ordinary binary64 values and a 10⁻¹¹ perturbation envelope. No case fell in the feasibility tolerance band. All 237 hashed comparison controls also passed.
3. **Challenge the added value.** The scalar passivity disks and supporting planes already settled 215 hard cases. A two-contraction bound added none. Direct constrained optimization found 294 of the 308 pairs. In total the stronger matrix method settled 200 additional stable cases on 51 files and found 14 more conflicting pairs than that local solver. Of the 200, 51 extended a run of the same stable verdict at one adjacent sampled frequency or more. This says nothing about a guaranteed continuous band.
4. **Replace the search engine.** Clarabel on the same transformed problem found certificates for the exact same 723 decisions. The 737 internal queries returned 735 AlmostSolved, one InsufficientProgress and one Solved. We trust the verified evidence, independently of status. The general solver's proposal step used 9.41 process seconds against 11.66 for the custom proposal step. There is no speed claim.

## Results by source

A decision is a row, load and budget. A case is a decision left open by the first pass. The last column counts stable verdicts beyond the stronger scalar comparisons. Its denominator is the full decision count if the question is overall benefit.

| Source | Files used | Decisions | Cases | Pass | Fail | Both | Extra stable |
|---|---:|---:|---:|---:|---:|---:|---:|
| Attenuator | 1 | 1,206 | 25 | 15 | 2 | 8 | 8 |
| Low-pass filters | 60 | 101,256 | 177 | 98 | 16 | 63 | 62 |
| Band-pass filters | 15 | 36,090 | 0 | 0 | 0 | 0 | 0 |
| Capacitors | 18 | 43,302 | 302 | 160 | 2 | 140 | 57 |
| Water-saturated clays | 15 | 36,090 | 0 | 0 | 0 | 0 | 0 |
| Through references | 3 | 7,218 | 27 | 15 | 0 | 12 | 2 |
| Switch 1 | 4 | 9,624 | 140 | 81 | 5 | 54 | 53 |
| Switch 2 | 5 | 12,030 | 52 | 20 | 1 | 31 | 18 |
| **Total** | **121** | **246,816** | **723** | **389** | **26** | **308** | **200** |

Source data are from five [KYOCERA AVX archives](transfer/inputs.csv), [Schmidt et al.](https://doi.org/10.5281/zenodo.15473270) and [Lucci and Pessoa](https://doi.org/10.5281/zenodo.20186567). No additional high-pass traces remained after development. The nominal frequencies and scenarios within a file are strongly dependent. Repeated settings of one switch do not create new hardware replicates. The high-impedance load at budget 0.05 alone accounts for 113 of the 200 extra answers. The transfer result should not be extrapolated to a production population.

### Exact accounting

* The selection included every remaining member of the five vendor archives, plus all 27 laboratory files. Among the 131 candidate traces one was identical to a pilot record and seven others repeated another candidate. The same positive-frequency binary64 sweep was used for duplicate detection before subsampling. Vendor and laboratory inputs have distinct formats.
* Two additional low-pass files used linear magnitude and angle. The locked vendor path expected dB, so they counted against the coverage gate. This left 121 out of 123 eligible files, 41,136 sampled rows and 72 files with hard cases. A later [separate calculation](transfer/magnitude.json) used the magnitude reader on those two files, adding 3,612 descriptive decisions. Three were hard, two universally clear and one conflicting pair. The stronger scalar comparison covered both new stable cases. The original denominators above remain unchanged.
* The technical gate required at least 90% resolution, at least 20 additional stable decisions over five files and two families, at least 95% of eligible files scored, and zero proof conflicts. These thresholds passed. An additional requirement for at least one extra stable decision in each of two laboratory collections failed. Neither band-pass filters nor the clay collection had any hard cases. This cannot establish the method's performance on hard cases from those domains.
* The main run took 90.78 CPU seconds and 92.16 elapsed seconds, with a recorded 146,083,840 bytes of peak process memory. A further exact proof replay took 9.66 CPU seconds. A second full run matched every published entry. No GPU or paid computation was involved.

## Reproduce

Python 3.12.14 on Windows was used for the numerical record. Use a fresh checkout. The first command checks the entire published census and rebuilds the decision gates locally. It uses no numerical dependencies.

~~~sh
python -B -S disks/transfer_audit.py
~~~

Install [the numerical packages](../requirements.txt) in a virtual environment. For a full measurement replay, the fetch step retrieves the 18 [pinned inputs](transfer/inputs.csv) from their original public sources and verifies size and SHA-256. Alternatively place files with the listed keys in `disks/cache/inputs`. No measurement is sent to another system by the analysis.

~~~sh
python -m pip install -r requirements.txt
python -B disks/transfer.py integrity
python -B disks/transfer.py fetch
python -B disks/transfer.py check
python -B -S disks/transfer_audit.py --proofs
python -B disks/magnitude.py
~~~

The last three commands use local input data. The full check includes numerical details that can differ across platforms and BLAS implementations. A differing detailed record should be investigated even if the labels agree. The independent proof checker takes the regenerated JSON lines from `disks/cache/replication`, verifies the committed digests and performs no optimization. Keep that folder local. It contains measured matrix entries.

### Earlier development comparison

The first pilot used 49 separate vendor files, 99,582 dependent decisions and 213 cases left open by the first screens. It resolved 125 passes, 17 failures and 71 conflicting pairs, including 84 additional stable decisions. These cases are excluded from the new comparison. After fetching the same pinned inputs, replay them with

~~~sh
python -B disks/pilot.py --cache disks/cache/inputs --check
python -B -S disks/replay.py --require-private
python -B disks/sdp.py --check
~~~

See [the pilot protocol](PROTOCOL.md), [the mathematical argument](RF_FEEDBACK.md), [the older numerical screens](../Reciprocal/BALL.md) and [independent polynomial checks](second.py). All checks apply to stated numerical models. There is no inference of field failure rates, systematic uncertainty or the minimum degree of a realizable device.
