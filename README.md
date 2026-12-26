# PortBounds

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Interactive Explorer](https://img.shields.io/badge/Explorer-Live_App-2f4f7f.svg)](https://toolbloxindex.github.io/PortBounds/)
[![Research Note](https://img.shields.io/badge/Research_Note-PDF_(6_pp.)-black.svg)](note/PortBounds.pdf)
[![Offline Proofs](https://img.shields.io/badge/Offline_Proofs-Python_3_stdlib-2f4f7f.svg)](#reproduce-and-verify-offline)

**Verifiable bounds on loaded reflection under passive reciprocal model error.** At 215.75 GHz on a calibrated on-wafer through measurement with a 25 ohm termination, two passive reciprocal models fitting the same S-parameter reading within the same spectral-norm budget reflect **8.00%** (10.971 dB) and **12.24%** (9.121 dB) of incident power, straddling a 10 dB (10%) return-loss requirement. PortBounds brackets the exact spectral budget at which disagreement first becomes possible (`[0.029797911293, 0.029797918332]` at 25 ohm, versus `> 0.29` at 50 ohm) and outputs exact rational and integer certificates that can be checked offline without the numerical optimizer that found them.

- **[Launch the live interactive explorer](https://toolbloxindex.github.io/PortBounds/)** (also self-contained offline in [`PortBounds.html`](PortBounds.html))
- **[Read the six-page research note (PDF)](note/PortBounds.pdf)**
- **[Read the locked 121-file measurement study](disks/RESULTS.md)**


## Try it in a minute

Open the **[live explorer](https://toolbloxindex.github.io/PortBounds/)** (or open [`PortBounds.html`](PortBounds.html) locally in any browser; it bundles all data and code and makes no network requests):

1. Select **215.75 GHz** and **25 ohm**. At spectral budget **0.02**, every admissible passive reciprocal model falls short of 10 dB (`Short`).
2. Raise the budget to **0.03**. Inspect two explicit admissible matrices giving opposite verdicts (`Both`). Switch to **50 ohm** at the same budget: every candidate now clears 10 dB (`Clear`).
3. Open **Nearest-fit discontinuity** to inspect two nonsymmetric paths approaching the same symmetric matrix while their unique spectral-norm nearest fits stay 0.2 apart (`169/1600` vs `81/1600` reflected power). Open **Measurement study** to filter the 121-file census by source family, load, and budget.

The measured examples use calibrated through readings from Ausden, Ridler, Rumiantsev, Martens, and Shang ([doi:10.5281/zenodo.22658069](https://doi.org/10.5281/zenodo.22658069), CC BY 4.0; companion paper [doi:10.1109/ARFTG65332.2025.11168146](https://doi.org/10.1109/ARFTG65332.2025.11168146)) with equal real 50 ohm port references. The illustrative budget (`0.06757432`) is the spectral diameter of ten port-1 repeat measurements applied around a separate port-2 reading and carries no assigned coverage probability.


## Locked transfer study (121 measurement files)

A pre-registered, hash-locked [transfer test](disks/TRANSFER.md) evaluated **121 usable Touchstone files** (out of 123 eligible after deduplicating 131 candidates and excluding two magnitude/angle vendor files outside the frozen dB reader) across **246,816 dependent decisions** (41,136 sampled rows at 25, 50, and 100 ohm with spectral budgets 0.01 and 0.05 against an illustrative 10 dB threshold).

The numerical first pass flagged 34,785 decisions as infeasible (`Empty`), settled 188,110 as stable (`38,559` pass, `149,551` fail), and found 23,198 opposing pairs (`Both`), leaving **723 hard cases** across 72 files. Exact matrix-weighted disk certificates resolved **all 723 hard cases** (`389` universal passes, `26` universal failures, `308` verified conflicting pairs):

| Source family | Files | Decisions | Hard | Pass | Fail | Both | Extra stable |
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

### Key controls, solver comparison, and negative results

- **Added value over scalar bounds:** Stronger scalar passivity disks and supporting planes already settled 215 of the 723 hard cases, and direct local optimization found 294 of the 308 pairs. Matrix-weighted certificates added **200 stable verdicts** across 51 files (**0.081%** of all 246,816 decisions; 113 from 100 ohm at budget 0.05; 51 extending an adjacent sampled run). A separate descriptive replay of the two excluded magnitude/angle files added 3,612 decisions (3 hard cases, zero extra stable verdicts).
- **Independent verification:** All 723 hard cases and 237 hashed comparison controls passed both the exact rational half-plane verifier and an independent integer-arc polynomial verifier, a second binary64 conversion, and a `1e-11` perturbation envelope.
- **Clarabel solver benchmark:** Running the general-purpose conic solver Clarabel on the same feedback-transformed quadratic matrix inequalities reproduced the exact same verified labels on all 723 decisions (`9.41 CPU s` for Clarabel's proposal step vs `11.66 CPU s` for the custom search; no computational speed claim is made, and the proof checkers call neither optimizer).
- **Failed broader transfer gate:** While the technical gate passed (`>= 90%` resolution, `>= 20` extra stable verdicts, `>= 95%` file coverage, zero conflicts), the pre-registered laboratory utility gate requiring extra stable verdicts in two distinct laboratory collections **failed** because neither the 15 water-saturated clay traces nor the 15 band-pass filter traces had any hard cases (`0` hard cases). Laboratory evidence therefore rests solely on two memristive switches and their through references.

See [`disks/RESULTS.md`](disks/RESULTS.md) for full timing (`90.78 CPU s` main run, `9.66 CPU s` replay), peak memory, pilot exclusion (`49` vendor files), and pinned-source replay instructions.


## Mathematical overview

| Question | Core result and proofs |
|---|---|
| Can an admissible model cross the power limit? | A transpose-preserving [feedback change of coordinates](disks/RF_FEEDBACK.md) $Y = X(I - GX)^{-1}$ makes $\Gamma_g(X) = Y_{11}$ linear and turns both constraints into convex quadratic matrix inequalities whenever $|1 - g S_{22}| \ge \delta |g|$. PSD trace weighting yields a complete family of rational outer disks checked without trigonometry. |
| Can the nearest passive reciprocal fit jump? | Under spectral-norm error, the unique nearest reciprocal contraction jumps by 0.2 across symmetric inputs ([two-port limit set](Reciprocal/LIMITS.md), flipping matched-load power between `169/1600` and `81/1600`), whereas Frobenius projection is continuous. See also [higher-dimensional classification](RowProjection/THEOREMS.md) and [Gram distance splitting](RowProjection/SPLIT.md). |
| Do pointwise checks control continuous bands? | [Two exact rational passive reciprocal fits](FieldFit/EXAMPLES.md) match on six nodes yet reflect `1/3969` vs `1/4` at $x = \sqrt{3}$. Pointwise feasibility suffices for continuous-band existence with [one terminated port](ManyLoads/THEOREM.md), but fails for [two terminated ports](ManyLoads/review/OBSTRUCTION.md) via a 3-port, 6-load (`5/26` cap) boundary-derivative obstruction. |


## Reproduce and verify offline

### 1. Standard-library exact verification (zero external dependencies)

With Python 3.12+ from the repository root, run the full offline exact certificate suite:

```sh
python -B -S verify.py
```

Individual components can also be verified directly with the standard library:

```sh
python -B -S disks/replay.py             # rational and integer certificate replay
python -B -S disks/near.py               # six measured admissibility and transition brackets
python -B -S disks/transfer_audit.py     # 121-file census and decision gates
python -B -S ManyLoads/check.py --check  # broadband rational fits and 3-port obstruction
```

Add `python -B verify.py --numeric --viewer` (with `requirements.txt` and Node.js installed) to run additional numerical tests and JavaScript checks.

### 2. Analyze a Touchstone `.s2p` measurement

Install the numerical dependencies into a virtual environment to generate certificates or transition brackets on your own two-port measurements:

```sh
python -m pip install -r requirements.txt
python -B disks/probe.py --demo 1 --load 25 --radius 0.05 --out point.json
python -B disks/probe.py --demo 2 --load 100 --margins --out switch.json
python -B -S disks/replay.py --file point.json
python -B -S disks/near.py switch.json 0.05
```

To test a custom Touchstone file at an exact positive frequency present in the sweep:

```sh
python -B disks/probe.py --file trace.s2p --hz 215750000000 --load 25 --radius 0.03
```

The [Touchstone reader](disks/touchstone.py) accepts single-sweep two-port Touchstone 1.x files in increasing frequency order with one explicit option line (such as `# GHz S RI R 50`) and nine values per row (`freq S11 S21 S12 S22`). `RI`, `MA`, and `DB` formats are supported with equal 50 ohm references (24 MiB limit; `MA` and `DB` round components to 14 decimal places; no interpolation or renormalization). Pass `--power 1/100` for a 20 dB limit (the rational verifier handles general thresholds; the separate integer-arc verifier targets 10 dB).

| Verdict | Certified meaning |
|---|---|
| **Clear** | At least one admissible model exists, and every admissible model passes. |
| **Short** | Admissible models exist, and every admissible model falls short. |
| **Both** | Two explicit admissible models witness opposite sides of the threshold. |
| **Empty** | A dual bound proves no passive reciprocal model lies within the budget. |
| **Open** | Numerical search did not settle the case (including possible boundary tangency). |


## Sources, attribution, and scope

- **Measured through examples:** Liam Ausden, Nick Ridler, Andrej Rumiantsev, Jon Martens, and Xiaobang Shang, *Dataset for the Comparison of Broadband Single-Sweep and Conventional Banded System On-Wafer S-Parameter Measurements up to 220 GHz*, Zenodo (2025), [doi:10.5281/zenodo.22658069](https://doi.org/10.5281/zenodo.22658069) (CC BY 4.0); accompanying paper in *2025 105th ARFTG Microwave Measurement Conference*, IEEE (2025), [doi:10.1109/ARFTG65332.2025.11168146](https://doi.org/10.1109/ARFTG65332.2025.11168146). Twenty-two excerpted rows appear in [`Reciprocal/certificates.json`](Reciprocal/certificates.json).
- **Transfer-study public datasets:** F. Schmidt et al., *Broadband Dielectric Analysis of Clays*, Zenodo (2025), [doi:10.5281/zenodo.15473270](https://doi.org/10.5281/zenodo.15473270); L. Lucci and L. Pessoa, *S-parameter Measurements of Memristors between 70 kHz and 160 GHz*, Zenodo (2026), [doi:10.5281/zenodo.20186567](https://doi.org/10.5281/zenodo.20186567); KYOCERA AVX design archives pinned by URL, size, and SHA-256 in [`disks/transfer/inputs.csv`](disks/transfer/inputs.csv).
- **Related termination-sensitivity literature:** A. Carlucci, T. Bradde, and S. Grivet-Talocia, *Improving Robustness to Termination Conditions in Passivity Enforcement of Rational Macromodels*, IEEE Trans. Compon. Packag. Manuf. Technol. **15** (2025), no. 1, 64-74, [doi:10.1109/TCPMT.2024.3407526](https://doi.org/10.1109/TCPMT.2024.3407526). See [`Reciprocal/RELATED.md`](Reciprocal/RELATED.md) and [`FieldFit/ENGINEERING.md`](FieldFit/ENGINEERING.md) for literature context and engineering limits.

**Research disclosure and limitations:** Authored by Tomás Correia (Delft University of Technology, ORCID [0009-0002-4052-0142](https://orcid.org/0009-0002-4052-0142)). AI mathematical reasoning tools assisted with proof exploration, adversarial auditing, exposition, and verification scripting; every finite certificate is independently checked offline in exact standard-library arithmetic via `python -B -S verify.py`. Independent human specialist peer review remains pending. Every claim is conditional on its stated single-frequency deterministic spectral-norm model and equal 50 ohm references; this repository offers no device qualification, systematic VNA uncertainty propagation, engineering warranty, or priority claim. Code and original documentation are licensed under the [MIT License](LICENSE).
