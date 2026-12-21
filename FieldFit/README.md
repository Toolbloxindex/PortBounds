# Can a passive fit meet the specified return loss?

Open [viewer.html](viewer.html) locally to compare two fitted two-ports through the same records. Move the frequency to \(\sqrt3\). Both fits are passive and reciprocal. One reflects 25% of incident power there. The other reflects just \(1/3969\) of incident power there and at most \(4/49\) at any frequency. The 10 dB requirement permits 10%. The second view shows how a fitted peak can narrow as a mode decays more slowly.

**The practical decision is whether to stop trying a requested fit.** For one fixed real load, a per-frequency tolerance at the tabulated samples, and a constant return-loss limit on each of finitely many closed passbands, test the samples separately. A certified impossibility at one sample rules out a compliant fit at every order. Simultaneous local witnesses at all samples suffice for some stable, real-rational, reciprocal passive fit obeying the continuous masks. In the constructive direction the order may be high and the poles may lie very close to the imaginary axis.

This answers an existence question. Evaluating a particular model or validating a device requires separate evidence. The same data allow a violation at any chosen untested positive frequency if only the samples and structural constraints are imposed. The examples are deliberately synthetic. This package includes no manufacturer records or calibration data.

| Reader's question | Where to look |
|---|---|
| What exactly is proved for one load, including stopband samples? | [FIT.md](FIT.md) |
| How can both example models match the data? | [EXAMPLES.md](EXAMPLES.md) |
| Can apparently passing data block every eligible model? | [OBSTRUCTIONS.md](OBSTRUCTIONS.md) |
| What does earlier work already cover, and when would this test mislead? | [ENGINEERING.md](ENGINEERING.md) |

## Offline replay

Use Python 3.11 or later with assertions enabled in this directory.

~~~text
python -B interpolate.py
python -B check_interpolation.py
python -B check_localization.py
python -B obstruction.py
~~~

These programs use the standard library only. The optional command below also requires a local Node.js executable. It checks the viewer's scalar formulas and control events against matrix calculations without opening a browser.

~~~text
python -B check_viewer.py
~~~

The example arithmetic supports the analytic proof. No scan of a frequency grid establishes a continuum claim. Keep the 100 Ω load on the 50 Ω reference ports fixed in all demonstrations. A matched 50 Ω test, several loads, and a frequency-dependent termination are different specifications.

The [recorded verification](replay.log) used Python 3.12.14 and Node.js 22.17.1. The [opening checks](PLAN_CHECKS.md) were specified before execution. The nested twelve-node model, pole-localization examples and viewer were added during development. Their controls were written before the first run. The viewer was tested through simulated controls and numerical comparisons, without an interactive visual inspection.
