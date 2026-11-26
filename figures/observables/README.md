# Student figures for the SSC Higgs analysis

Tyler and Manoli can make all four panels from the four binned CSV files in [student-histograms.zip](student-histograms.zip). Extract the archive in a working directory. Save each finished plot as a single-panel PDF in this folder using the filename below. Recompile with `latexmk -pdf main.tex` from the manuscript root. Each PDF replaces its own frame in the draft.

| Panel | Input CSV | Observable | PDF to add |
| --- | --- | --- | --- |
| (a) | `pt_gamma2.csv` | Transverse momentum of the softer of the two leading photons [GeV] | `diphoton-subleading-pt.pdf` |
| (b) | `pt_gg.csv` | Transverse momentum of that photon pair [GeV] | `diphoton-pair-pt.pdf` |
| (c) | `mZ2.csv` | Mass of the other dilepton pair after choosing the pair closest to the Z pole [GeV] | `fourlepton-z2-mass.pdf` |
| (d) | `min_delta_r.csv` | Smallest ΔR among the six pairs in the selected quadruplet [dimensionless] | `fourlepton-min-dr.pdf` |

## What to plot

Use expected events per bin in one experiment at 40 TeV. Multiply each bin cross section in pb by `1000 × 2.304889` to obtain events at the luminosity used for the final mass spectra. Stack the backgrounds and draw the physical signal over the stack as an S+B line. Label the vertical axis “Expected events / bin”. Use the same colour for a given process in both panels of a decay mode.

- **Diphotons.** The two CSVs already require two photon candidates. Use `x_center ± bin_width/2` for the edges and `scaled_bin_value` for the bin cross section. The included exports use `display_scale = 1`. The `cross_section_pb` column here gives the whole sample cross section and repeats in every bin. Include the ggF signal and all five backgrounds (prompt diphotons, the gluon box, photon + jet, double-fake dijets and dielectrons). Mark 20 GeV in (a) and 40 GeV in (b). The latter is a reference line for the tagged selection. These inclusive histograms precede lepton tagging and contain only ggF signal. They have no Higgs mass window. The finer-binned discovery mass fit uses additional simulation and includes associated Higgs production.
- **Four leptons.** Select rows with `profile == "ssc"`, `region == "selected"`, `channel == "inclusive"` and `bin_type == "regular"`. Use `low` and `high` as the edges. Here `cross_section_pb` *is* the per-bin cross section. The inclusive rows combine all three reconstructed flavours. Sum the seven signal production modes and include both continuum processes and all three heavy-flavour samples. The three heavy-flavour samples have zero selected entries in these exports. State that in the caption or legend. Their integrated upper bound cannot supply a differential shape. These panels precede both the classifier cut and the Higgs mass window.

## Reproduce the inputs

The four archived CSVs are copies of the baseline reports from the `ssc40-20261118` student release, checked with HiggsSSC revision `2f510c0`. To regenerate them on Timur, use the student workspace setup in the analysis repository and run the following from its root with a fresh result name.

```bash
python3 student_events.py report --channel diphoton --name paper_observables
python3 student_events.py report --profile ssc --name paper_observables
```

The diphoton files are in `hgammagamma/student_runs/ssc40-20261118/results/paper_observables/report_ssc/data/`. The four-lepton files are in `hfourlepton/student_runs/ssc40-20261118/results/paper_observables/report_ssc/observables/data/`. The four-lepton archive came from the joint SSC and ideal-detector report. Requesting only SSC produces the same rows for the filters above. The default reports quote event yields at 100 fb⁻¹, so use their physical cross-section columns and the common luminosity specified above.
