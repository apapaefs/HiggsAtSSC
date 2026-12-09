# Expected sensitivity to a 125 GeV Higgs boson at the Superconducting Super Collider

Build the draft with `latexmk -pdf main.tex` from this directory. The complete LaTeX input, bibliography and displayed figures are included. A rendered copy is in [output/pdf/higgs-ssc-epjplus.pdf](output/pdf/higgs-ssc-epjplus.pdf).

One SSC experiment reaches a 50% probability of global 5σ discovery at **2.117 fb⁻¹** and a 90% probability at **3.369 fb⁻¹** with the nominal background spectra. The nominal four-lepton model uses prompt backgrounds and sets heavy-flavour and instrumental yields to zero. At 10 fb⁻¹ per design year these exposures correspond to 2.54 and 4.04 months. Using a common threshold that covers the tested diphoton and electroweak four-lepton spectra, 4.62 fb⁻¹ gives 90.47 ± 0.06% discovery probability for the nominal signal and backgrounds. [Numerical results and statistical checks](https://github.com/apapaefs/HiggsSSC/tree/18c97900b4369a541121f38d313ac8b03a61418a/discovery/historical/reach/direct-ew)

The companion analysis supplies the event selections, spectra, comparisons with earlier experiments and the startup schedules. Its `paper` submodule pins the manuscript revision. The combined reach uses independent samples for all three flavours of the non-Higgs electroweak four-lepton plus two-jet background. The paper also gives the channel-by-channel results and background variations obtained with the earlier importance-sampled estimate. [HiggsSSC analysis](https://github.com/apapaefs/HiggsSSC)

From the analysis checkout, the following commands rebuild the tables and plots, compare the manuscript inputs with their archived analysis products, and compile the draft.

```bash
python3 -m pip install -r discovery/requirements.txt
python3 student_events.py historical --require-complete --output results/historical-replay
python3 discovery/historical/reach/direct_ew.py --output results/direct-ew
git submodule update --init paper
python3 discovery/historical/paper_inputs.py results/historical-replay paper --weighted-ew --direct-ew-fit results/direct-ew
latexmk -pdf -cd paper/main.tex
```

The analysis replay compares the independent output against the archived numerical tables and checks the rendered plots when Poppler is installed. The manuscript audit also matches the discovery probabilities, calendar dates and derived design months. The public analysis replay can be run independently of the manuscript checkout.
