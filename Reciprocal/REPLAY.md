# Replaying the measurement sweeps

The main README gives a fully offline path using bundled licensed excerpts. This optional replay requires separately obtained public archives. No manufacturer library is redistributed. A complete local run during the study used one CPU thread with Python 3.12.14, NumPy 2.5.5 and SciPy 1.18.1. Set numerical thread counts to one, including OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS. Use a fresh copy for each run since several scripts intentionally refuse to replace outputs.

## Inputs

Use the URLs in sources.csv if independently authorized to obtain those data. Save each archive unaltered under its key in a folder named cache beside the scripts. The source verifier checks SHA-256 and length without connecting to a network. The examples require only onwafer.zip. The prospective transfer requires avx0.zip through avx4.zip. Earlier measurements additionally use mono.zip, wire.zip, cap.zip, S_shunt.zip, nist.zip and the 24 files listed in new_sources.csv.

~~~
python -B verify_sources.py
python -B check_certificates.py cache/onwafer.zip
~~~

Missing optional inputs are listed, and mismatched data fail verification. The local copies are excluded from this package. The ZIP members are read in memory.

## Replays

From the package root, run these as needed. Saved observations are in receipts, leaving the root available for fresh results.

~~~text
python -B avx_inventory.py
python -B score_avx.py avx
python -B check_reverse.py
python -B score_avx.py through
python -B score_ball.py synthetic
python -B score_ball.py study
python -B score_ball_witness.py
python -B make_certificates.py
~~~

The last command reconstructs certificates.json. Run it in a separate fresh scratch copy without the bundled certificates.json after generating ball_pair.json. The rational checker can then verify the regenerated certificates. The primary verified pair data need only the bundled JSON.

~~~text
python -B score_return.py held
python -B score_return.py dev
python -B score_nist.py
python -B score_reciprocal.py
python -B score_limits.py
python -B controls.py small
python -B controls.py repeat
~~~

The last command reconstructs example.json and requires a separate scratch copy without the bundled example.json. The repeat script can emit a numerical warning when a direct reflection is zero in an unrelated extremal sample. The selected example and all reported repeat statistics are finite.

## Plans and records

The plans folder holds the original study decisions and lock records. The supplied hashes are local records, not external preregistration. The original held measurement was attempted first with a 300 kB retrieval limit, which failed on all 24 series files. AMEND_RETURN.md permitted an increased limit, leaving all URLs unchanged. Only the URLs, file hashes and scoring logic are necessary here. Original retrieval helpers are omitted. Some historical locks mention these omitted helpers and raw inventory files. They are retained as chronological evidence. The prospective transfer's final decision code and precommitted plan are supplied.

The measured CPU and elapsed times are environment-specific. The complete-source replay rebuilds all comparisons and witnesses. The summarized labels and timing receipts allow local inspection before obtaining the source archives. No executable in the bundle sends data or modifies source archives.
