# Rebuild the research note

The six-page [PDF](PortBounds.pdf) uses measured examples from [Ausden and colleagues](https://doi.org/10.5281/zenodo.22658069) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The report and [diagram](example.svg) transform two candidate matrices into reflected power and return loss. The table comes from the fixed [transfer results](../disks/transfer/results.json). The example curves on page 5 are synthetic. See [the formula and exact controls](../FieldFit/EXAMPLES.md).

Use a Python 3.12 environment. The build reads the saved results, checks the six measured brackets and the census, embeds fonts available through Matplotlib, and verifies the PDF page count and text. It makes no network requests.

~~~sh
python -m pip install -r note/requirements.txt
python -B note/build.py
python -B note/build.py --check
~~~

An invariant rendering was used on Windows. The last check requires the same fonts and rendering stack for byte equality. Numerical study results are independent of PDF bytes.
