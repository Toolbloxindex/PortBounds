# PortBounds

**Could a passive, reciprocal model change a measured pass into a fail?**

At **215.75 GHz**, two admissible models of the same through measurement reflect **8.00%** and **12.24%** of incident power. A 10 dB return-loss specification allows 10%. Which answer you get depends on how you fit the measurement.

PortBounds asks how much error would first permit that disagreement. At any given frequency it can supply a mathematical exclusion, two concrete counterexamples, or an explicit unresolved result. You can check the evidence without the optimizer that found it.

[Read the six-page research note](note/PortBounds.pdf) · [Download the offline explorer](https://raw.githubusercontent.com/Toolbloxindex/PortBounds/main/PortBounds.html) · [Read the measurement study](disks/RESULTS.md)

![Two admissible fits on either side of the power threshold, with the budget at which they first disagree](note/example.svg)

## Try it in a minute

Save [PortBounds.html](PortBounds.html) and open it locally in a modern browser. It contains all its data and code.

1. Choose **215.75 GHz** and **25 Ω**. Set the spectral budget to **0.02**. Every admissible model falls short of 10 dB.
2. Raise the budget to **0.03**. Inspect two model matrices that give opposite answers. Switch to **50 Ω** at that same budget. All candidates now pass.
3. Choose **Nearest-fit discontinuity** to watch two measurement paths approach the same input while their closest fits stay 0.2 apart. In **Measurement study**, filter the independent results by source, load and budget.

These examples use selected [through measurements by Ausden and colleagues](https://doi.org/10.5281/zenodo.22658069), with equal real 50 Ω references. The example budget comes from ten repeat measurements at one port and is applied to a separate reading at the other port. It has no assigned coverage probability.

## Check the result locally

With Python 3.12, run the standard-library checks offline from the project root.

~~~sh
python -B -S verify.py
~~~

For a new analysis install the numerical packages into a virtual environment. The commands below generate a single-frequency proof and a bracket on the smallest error that permits both answers. The last two commands need only the standard library.

~~~sh
python -m pip install -r requirements.txt
python -B disks/probe.py --demo 1 --load 25 --radius 0.05 --out point.json
python -B disks/probe.py --demo 2 --load 100 --margins --out switch.json
python -B -S disks/replay.py --file point.json
python -B -S disks/near.py switch.json 0.05
~~~

### Bring a measurement

~~~sh
python -B disks/probe.py --file trace.s2p --hz 215750000000 --load 25 --radius 0.03
~~~

Choose an exact positive frequency present in your file. The [reader](disks/touchstone.py) expects a single two-port Touchstone 1.x sweep in increasing order. Include one explicit option line, for example `# GHz S RI R 50`, and nine values per row in frequency, S11, S21, S12, S22 order. RI, MA and DB are supported with equal 50 Ω references and a 24 MiB file limit. MA and DB conversion rounds each component to 14 decimal places. The proof applies to the converted numbers. No interpolation or renormalization is performed. Output files include the selected coefficients and should be handled like the input data.

| Answer | What the proof establishes |
|---|---|
| **Clear** | At least one admissible model exists. All admissible models pass. |
| **Short** | Models exist, and all fall short. |
| **Both** | Two explicit models meet the same constraints and disagree. |
| **Empty** | The budget cannot accommodate a passive reciprocal matrix. |
| **Open** | The evidence does not settle the question. |

The default permitted power fraction is 0.1. Use `--power 1/100` for 20 dB. The rational verifier checks general thresholds. The separate integer-arc verifier is specialized to 10 dB. Equality and exceptionally narrow gaps can remain open. The program refuses to overwrite an existing output.

## What changed on new files?

The [locked test](disks/TRANSFER.md) examined 121 usable traces from component libraries, clay measurements, two memristive switches and through references. Across 246,816 dependent decisions, the first numerical checks left 723 hard cases. The full method resolved all 723 with exact proofs.

| Outcome on those cases | Count |
|---|---:|
| Every model passed | 389 |
| Every model fell short | 26 |
| Two admissible models disagreed | 308 |

The stronger comparison methods already settled many of these. **200 stable answers** went beyond the stronger scalar bounds, or **0.081% of all decisions**. A general-purpose solver on the same transformed problem matched all 723 results, with a faster proposal step. The clay data produced no hard cases. The [full breakdown](disks/RESULTS.md) includes controls, file exclusions, negative results, timing and replay instructions.

## Three different mathematical questions

| Question | Result and supporting work |
|---|---|
| Can an admissible model cross the power limit? | A [feedback transformation](disks/RF_FEEDBACK.md) turns loaded reflection into a matrix entry. Positive semidefinite weights produce scalar disks. Exact arithmetic checks whether their intersection excludes the threshold circle. |
| Can a nearest fit jump discontinuously? | The [two-port result](Reciprocal/LIMITS.md) gives all limiting directions. The [higher-dimensional problem](RowProjection/THEOREMS.md) has a classification of uniqueness and a [Gram matrix distance formula](RowProjection/SPLIT.md). |
| Can one rational passive fit satisfy continuous limits? | [Two explicit fits through the same data](FieldFit/viewer.html) disagree between samples. A [construction for one terminated port](ManyLoads/README.md) and a [counterexample for two](ManyLoads/review/OBSTRUCTION.md) show when pointwise tests suffice for existence. |

One pointwise certificate cannot qualify a device or guarantee its behavior between samples. A broadband existence proof may allow high order and slow decay. Every claim is conditional on its stated mathematical model.

## Reproduction and scope

* `python -B verify.py --numeric --viewer` adds numerical experiments and interface tests using the requirements above and Node.js. The tests exercise JavaScript, numerical outputs and simulated controls, without a browser rendering check.
* [Measurement replay](disks/RESULTS.md) and [input manifest](disks/transfer/inputs.csv) cover the independent study. [Earlier sweep notes](Reciprocal/REPLAY.md) cover the development work.
* To rebuild the note, also install [its separate requirements](note/requirements.txt) and run `python -B note/build.py`. The [standalone view builder](viewer/build.py) needs only Python.
* [Research context](Reciprocal/RELATED.md) and the [engineering limits](FieldFit/ENGINEERING.md) distinguish established mathematical tools from the specific questions investigated here. Internal independent implementations are computational checks. There has been no external peer review.

The [22 excerpted numeric rows](Reciprocal/certificates.json) are credited to Liam Ausden, Nick Ridler, Andrej Rumiantsev, Jon Martens and Xiaobang Shang under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The analysis selects rows, computes distances and constructs alternative models. Other original measurement files remain with their providers. Historical plans and reviews keep their original wording and file hashes.
