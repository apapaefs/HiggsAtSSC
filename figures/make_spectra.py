"""Reproduce the SSC mass spectra and local p-values, optionally refitting the discovery exposures."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

for variable in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import norm, poisson


HERE = Path(__file__).resolve().parent


def read_csv(path):
    table = np.genfromtxt(path, delimiter=",", names=True)
    return {name: table[name] for name in table.dtype.names}


def local_p_plot(exp, local_threshold, path):
    """Find the median score with a 125 GeV signal, then integrate the null tail at that score."""
    from likelihood import ALPHA
    from plots import style

    signal = exp.lumi * exp.window_counts(exp.sig[None, :])[0]
    background = exp.lumi * exp.b_window
    photon_z = exp.strength * exp.response
    p_photon = norm.sf(photon_z)
    combined = p_photon.copy()
    active = exp.stop > exp.start
    for i in np.flatnonzero(active):
        mean = background[i] + signal[i]
        counts = np.arange(1 + int(poisson.isf(1.e-16, mean)))
        count_scores = counts * exp.log_weight[i]
        p_counts = poisson.pmf(counts, mean)

        def signal_tail(score):
            return p_counts @ ndtr((count_scores - score) / exp.strength)

        # The injected Gaussian score shifts the median by strength * photon_z[i].
        median = brentq(lambda score: signal_tail(score) - .5, -10*exp.strength,
                        count_scores[-1] + 10*exp.strength) + exp.strength * photon_z[i]
        combined[i] = poisson.pmf(counts, background[i]) @ ndtr((count_scores - median) / exp.strength)
    count_median = poisson.ppf(.5, (signal + background)[active])
    p_four = poisson.sf(count_median - 1, background[active])

    fig, ax = plt.subplots(figsize=(8.5, 4.9), layout="constrained")
    style(ax)
    ax.semilogy(exp.masses, combined, color="#213d50", lw=2.3, label="Combined")
    ax.semilogy(exp.masses, p_photon, color="#347c9f", ls="--", label="Inclusive diphotons")
    ax.semilogy(exp.masses[active], p_four, color="#6d4b80", label="Four leptons")
    for p, label in [(ALPHA, r"Local $5\sigma$"), (local_threshold, r"Global $5\sigma$ threshold")]:
        ax.axhline(p, color="#62686c", ls=":", lw=1)
        ax.text(.99, p * 1.28, label, transform=ax.get_yaxis_transform(), ha="right", fontsize=9)
    ax.set(xlabel="Tested Higgs mass [GeV]", ylabel="Median local background p-value",
           ylim=(min(local_threshold / 3, combined.min() / 2), 2.3),
           xlim=(exp.masses[0], exp.masses[-1]),
           title=rf"One 40 TeV SSC experiment, $m_H=125$ GeV, {exp.lumi:.2f} fb$^{{-1}}$")
    ax.legend(frameon=False, loc="center left", fontsize=9)
    fig.savefig(path, bbox_inches="tight", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis_root", type=Path, help="Checkout of apapaefs/HiggsSSC at 356d12c or compatible")
    parser.add_argument("--refit", action="store_true", help="Recalculate exposures with 40,000 pseudo-experiments")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    discovery = args.analysis_root.resolve() / "discovery"
    sys.path.insert(0, str(discovery / "mass_scan/gem_range/lepton_tag"))
    from inclusive_four import InclusiveFourExperiment, calculate, load_inputs
    from discovery_spectra import plot_discovery_spectra
    from input_data import SIGNAL

    photons, four = load_inputs(discovery)
    args.output.mkdir(parents=True, exist_ok=True)
    if args.refit:
        upper = json.loads((discovery / "published/results.json").read_text())["fourlepton"]["upper"]
        report = calculate(photons, four, upper)
        (args.output / "inclusive-four.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    else:
        report = json.loads((HERE / "inclusive-four.json").read_text())

    median = next(row for row in report["crossings"] if row["target_power"] == .5)
    exposure = median["luminosity_fb_inverse"]
    exp = InclusiveFourExperiment(photons, four, exposure)
    local_p_plot(exp, norm.sf(median["local_z_for_global_five"]), args.output / "two-channel-local-p.pdf")
    cal = photons.fixed
    bins = read_csv(discovery / "published/mass_spectrum.csv")
    selected = read_csv(discovery / "published/fourlepton_mass_spectrum.csv")
    fiducial = read_csv(discovery / "data/fourlepton-fiducial.csv")
    # Substitute the inclusive ggF + WH + ttH template and its corresponding sideband fit.
    bins[SIGNAL] = cal.signal
    bins["sideband_fit_fb"] = cal.truth - (1 + cal.center) * cal.signal
    np.testing.assert_allclose(selected["signal_fb"].sum(), exp.true_signal)
    np.testing.assert_allclose(selected["qq_continuum_fb"].sum() + selected["gg_continuum_fb"].sum(),
                               exp.b_window[exp.anchor])
    with TemporaryDirectory() as directory:
        temp = Path(directory)
        plot_discovery_spectra(bins, selected, exposure, temp, spurious_mu=cal.center, fiducial_fourlepton=fiducial)
        for name in ("discovery-diphoton.pdf", "discovery-fourlepton.pdf"):
            shutil.copyfile(temp / name, args.output / name)

    window = (bins["low_gev"] >= 120) & (bins["high_gev"] <= 130)
    yields = {"Diphoton": (cal.signal[window].sum(), (cal.truth - cal.signal)[window].sum()),
              "Four-lepton": (exp.true_signal, exp.b_window[exp.anchor])}
    for channel, (s, b) in yields.items():
        print(f"{channel} 120–130 GeV at {exposure:.6f} fb^-1: {exposure*s:.6f} signal, "
              f"{exposure*b:.6f} background, S/B = {s/b:.6f}")


if __name__ == "__main__":
    main()
