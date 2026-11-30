# When could the SSC have discovered the Higgs boson?

Build the draft with `latexmk -pdf main.tex` from this directory. The complete LaTeX input, bibliography and displayed figures are included. A rendered copy is in [output/pdf/higgs-ssc-epjplus.pdf](output/pdf/higgs-ssc-epjplus.pdf).

The companion [HiggsSSC analysis](https://github.com/apapaefs/HiggsSSC) supplies the event selections, weighted spectra, validation against earlier experiments, statistical calculations and the startup schedules. Its `paper` submodule pins this manuscript to the corresponding calculation. The historical benchmark in this version uses 200,000 quark-continuum showers per flavour and five rare prompt four-lepton samples. The reach table identifies the processes included.

From the analysis checkout, the following commands rebuild the tables and plots, compare the manuscript inputs with their archived analysis products, and compile the draft.

```bash
python3 -m pip install -r discovery/requirements.txt
python3 student_events.py historical --output results/historical-replay
git submodule update --init paper
python3 discovery/historical/paper_inputs.py discovery/historical paper --prefix-200k
latexmk -pdf -cd paper/main.tex
```

The analysis replay compares the independent output against the archived numerical tables and checks the rendered plots when Poppler is installed. The manuscript audit also matches the discovery probabilities, calendar dates and derived design months. The public analysis replay can be run independently of the manuscript checkout.
