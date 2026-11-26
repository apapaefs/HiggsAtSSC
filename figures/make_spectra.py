"""Generate the manuscript figures from the accompanying HiggsSSC analysis checkout."""
import argparse
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis_root", type=Path, help="Checkout of apapaefs/HiggsSSC at 356d12c or compatible")
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    discovery = args.analysis_root.resolve() / "discovery"
    scan_dir = discovery / "mass_scan/gem_range/three_channel"
    sys.path.insert(0, str(scan_dir))
    from scan_three import load_model
    from discovery_spectra import plot_discovery_spectra
    from input_data import SIGNAL
    from refit import PLOT_GROUPS
    from tagged_spectrum import draw_spectrum

    tagged = scan_dir.parent / "lepton_tag/background_mc/final"
    report = json.loads((scan_dir / "nominal.json").read_text())
    median = next(row for row in report["crossings"] if row["target_power"] == 0.5)
    exposure = median["luminosity_fb_inverse"]
    model, _, _ = load_model("nominal")

    def read_csv(path):
        table = np.genfromtxt(path, delimiter=",", names=True)
        return {key: table[key] for key in table.dtype.names}

    photons = read_csv(discovery / "published/mass_spectrum.csv")
    selected = read_csv(discovery / "published/fourlepton_mass_spectrum.csv")
    fiducial = read_csv(discovery / "data/fourlepton-fiducial.csv")
    spectrum = read_csv(tagged / "tagged-spectrum.csv")
    # The inclusive export has the five common backgrounds. Replace its ggF-only
    # signal and background calibration with those of the exclusive untagged fit.
    calibration = model.fixed
    photons[SIGNAL] = calibration.signal
    photons["sideband_fit_fb"] = calibration.truth - (1 + calibration.center) * calibration.signal

    result = dict(crossings=[median], signal_in_true_window_fb=report["tagged_signal_fb"],
                  background_in_true_window_fb=report["tagged_background_fb"])
    np.testing.assert_allclose(selected["signal_fb"].sum(), report["four_signal_fb"])
    np.testing.assert_allclose(selected["qq_continuum_fb"].sum() + selected["gg_continuum_fb"].sum(),
                               report["four_background_fb"])
    np.testing.assert_allclose(sum(spectrum[k] for k in PLOT_GROUPS), spectrum["background_fb"])
    args.output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as directory:
        temp = Path(directory)
        plot_discovery_spectra(photons, selected, exposure, temp, spurious_mu=calibration.center,
                               fiducial_fourlepton=fiducial)
        draw_spectrum(result, np.r_[spectrum["low_gev"], spectrum["high_gev"][-1]], spectrum["signal_fb"],
                      [spectrum[key] for key in PLOT_GROUPS], list(PLOT_GROUPS),
                      [color for _, color in PLOT_GROUPS.values()], [label for label, _ in PLOT_GROUPS.values()], temp)
        for name in ("discovery-diphoton", "tagged-spectrum", "discovery-fourlepton"):
            shutil.copyfile(temp / f"{name}.pdf", args.output / f"{name}.pdf")
    shutil.copyfile(scan_dir / "local-p.pdf", args.output / "three-channel-local-p.pdf")

    window = (photons["low_gev"] >= 120) & (photons["high_gev"] <= 130)
    bkg = calibration.truth - calibration.signal
    print(f"Untagged 120–130 GeV at {exposure:.4f} fb^-1: "
          f"{exposure * calibration.signal[window].sum():.2f} signal, {exposure * bkg[window].sum():.2f} background")


if __name__ == "__main__":
    main()
