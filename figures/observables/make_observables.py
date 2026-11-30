"""Generate the four observable panels in Fig. 1 from student-histograms.zip."""
import csv
import json
from pathlib import Path
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, LogLocator, MultipleLocator
import numpy as np


HERE = Path(__file__).resolve().parent
ZIP_PATH = HERE / "student-histograms.zip"
SCAN_RESULT = json.loads((HERE.parent / "inclusive-four.json").read_text())
LUMINOSITY_FB_INV = next(row["luminosity_fb_inverse"] for row in SCAN_RESULT["crossings"]
                         if row["target_power"] == 0.5)
FACTOR = 1000.0 * LUMINOSITY_FB_INV

SIGNAL_COLOR = "#a52a31"
BACKGROUND_COLOR = "#203444"
SIGNAL_FILL = "#f5dfdc"

DIPHOTON_BACKGROUNDS = (
    ("bkg_prompt_aa", r"Prompt $\gamma\gamma$", "#69a9bd"),
    ("bkg_loop_gg_aa", r"$gg\to\gamma\gamma$ box", "#b3dcd2"),
    ("bkg_gamma_j", r"$\gamma+$jet", "#e9a65b"),
    ("bkg_dijet_double_fake", "Dijet double fake", "#b687a7"),
    ("bkg_dy_ee", "Drell\u2013Yan $e^+e^-$", "#64707b"),
)

FOURLEPTON_COLORS = ("#69a9bd", "#b3dcd2", "#b687a7")


def _style_axes(ax, *, log_y=False):
    ax.tick_params(which="both", direction="in", top=True, right=True, labelsize=9.5)
    ax.tick_params(which="major", length=4.8)
    ax.tick_params(which="minor", length=2.5)
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    if log_y:
        ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=10))
    else:
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.margins(x=0)


def _save_pdf(fig, name):
    out = HERE / f"{name}.pdf"
    fig.savefig(out, bbox_inches="tight", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def _load_diphoton(zf, csv_name):
    rows = list(csv.DictReader(zf.read(csv_name).decode().splitlines()))
    samples = {}
    edges_ref = None
    for row in rows:
        scale = float(row["display_scale"])
        if not np.isclose(scale, 1.0):
            raise ValueError(f"Expected display_scale=1.0 in {csv_name}, got {scale}")
        x_center = float(row["x_center"])
        width = float(row["bin_width"])
        samples.setdefault(row["sample"], []).append(
            (x_center - width / 2.0, x_center + width / 2.0, float(row["scaled_bin_value"]) * FACTOR)
        )
    parsed = {}
    for sample, entries in samples.items():
        entries.sort(key=lambda item: item[0])
        edges = np.array([entries[0][0], *(item[1] for item in entries)], dtype=float)
        if edges_ref is None:
            edges_ref = edges
        elif not np.allclose(edges, edges_ref):
            raise ValueError(f"Inconsistent bin edges for {sample} in {csv_name}")
        parsed[sample] = np.array([item[2] for item in entries], dtype=float)
    return edges_ref, parsed


def _plot_diphoton_panel(edges, parsed, *, xlabel, out_name, vline_x=None, vline_label=None):
    fig, ax = plt.subplots(figsize=(5.0, 3.65), layout="constrained")
    _style_axes(ax, log_y=True)

    stack = np.zeros_like(parsed["signal_gg_h_aa"])
    handles = []
    for key, label, color in DIPHOTON_BACKGROUNDS:
        above = stack + parsed[key]
        handles.append(
            ax.stairs(above, edges, baseline=stack, fill=True, facecolor=color, linewidth=0, label=label)
        )
        stack = above

    sig = parsed["signal_gg_h_aa"]
    total_line = ax.stairs(
        stack + sig, edges, baseline=None, color=SIGNAL_COLOR, lw=1.9, label="Signal + background"
    )
    sig_line = ax.stairs(
        sig, edges, baseline=None, color=SIGNAL_COLOR, lw=1.6, ls="--", label=r"ggF signal ($H\to\gamma\gamma$)"
    )

    ax.set_yscale("log")
    ax.set_xlim(0.0, 300.0)
    ax.set_ylim(0.1, 2.0e7)
    ax.xaxis.set_major_locator(MultipleLocator(50))
    if vline_x is not None:
        ax.axvline(vline_x, color=BACKGROUND_COLOR, lw=1.1, ls=(0, (4, 3)))
        ax.text(
            vline_x + 5.0,
            2.5e6,
            vline_label,
            color=BACKGROUND_COLOR,
            fontsize=8.8,
            va="top",
            ha="left",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.82, pad=1.2),
        )

    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel("Expected events / 25 GeV", fontsize=10)
    ax.set_title(f"SSC projection (40 TeV, {LUMINOSITY_FB_INV:.2f} fb$^{{-1}}$)", loc="right", fontsize=9.5, pad=6)
    ax.legend(
        handles=[total_line, sig_line, *handles],
        loc="upper right",
        ncol=1,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.88,
        fontsize=7.9,
        handlelength=1.8,
    )
    _save_pdf(fig, out_name)
    return float(sig.sum()), float(stack.sum())


def _load_fourlepton(zf, csv_name):
    rows = [
        row
        for row in csv.DictReader(zf.read(csv_name).decode().splitlines())
        if row["profile"] == "ssc"
        and row["region"] == "selected"
        and row["channel"] == "inclusive"
        and row["bin_type"] == "regular"
    ]
    grouped = {"signal": {}, "qq": {}, "gg": {}, "hf": {}}
    for row in rows:
        sample = row["sample"]
        if sample.startswith("signal_"):
            grp = "signal"
        elif sample.startswith("bkg_qq_"):
            grp = "qq"
        elif sample.startswith("bkg_gg_"):
            grp = "gg"
        elif sample in ("bkg_zbb_ee", "bkg_zbb_mumu", "bkg_ttbar"):
            grp = "hf"
        else:
            raise ValueError(f"Unexpected sample {sample} in {csv_name}")
        key = (float(row["low"]), float(row["high"]))
        grouped[grp][key] = grouped[grp].get(key, 0.0) + float(row["cross_section_pb"]) * FACTOR

    bins = sorted(grouped["signal"])
    edges = np.array([bins[0][0], *(hi for _, hi in bins)], dtype=float)
    arrays = {grp: np.array([grouped[grp][k] for k in bins], dtype=float) for grp in grouped}
    if np.any(arrays["hf"] != 0.0):
        raise ValueError(f"Expected zero selected heavy-flavour yield in {csv_name}")
    return edges, arrays


def _plot_fourlepton_panel(edges, arrays, *, xlim, major_tick, xlabel, ylabel, vline_x=None, vline_label=None, out_name):
    fig, ax = plt.subplots(figsize=(5.0, 3.65), layout="constrained")
    _style_axes(ax, log_y=False)

    qq = arrays["qq"]
    gg = arrays["gg"]
    hf = arrays["hf"]
    sig = arrays["signal"]
    bkg = qq + gg + hf

    p_qq = ax.stairs(qq, edges, fill=True, facecolor=FOURLEPTON_COLORS[0], linewidth=0, label=r"$q\bar{q}\to 4\ell$")
    p_gg = ax.stairs(qq + gg, edges, baseline=qq, fill=True, facecolor=FOURLEPTON_COLORS[1], linewidth=0, label=r"$gg\to 4\ell$")
    p_hf = ax.stairs(bkg, edges, baseline=qq + gg, fill=True, facecolor=FOURLEPTON_COLORS[2], linewidth=0, label=r"$Zb\bar{b},\,t\bar{t}$ (0 selected)")
    ax.stairs(bkg + sig, edges, baseline=bkg, fill=True, facecolor=SIGNAL_FILL, linewidth=0)
    p_tot = ax.stairs(bkg + sig, edges, baseline=None, color=SIGNAL_COLOR, lw=1.9, label="Signal + background")
    ax.stairs(bkg, edges, baseline=None, color=BACKGROUND_COLOR, lw=0.8)

    visible = (edges[:-1] >= xlim[0]) & (edges[1:] <= xlim[1])
    ymax = float(np.max((bkg + sig)[visible])) * 1.32
    ax.set_xlim(*xlim)
    ax.set_ylim(0.0, ymax)
    ax.xaxis.set_major_locator(MultipleLocator(major_tick))

    if vline_x is not None:
        ax.axvline(vline_x, color=BACKGROUND_COLOR, lw=1.1, ls=(0, (4, 3)))
        ax.text(
            vline_x + 2.0,
            ymax * 0.94,
            vline_label,
            color=BACKGROUND_COLOR,
            fontsize=8.8,
            va="top",
            ha="left",
        )

    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.set_title(f"SSC projection (40 TeV, {LUMINOSITY_FB_INV:.2f} fb$^{{-1}}$)", loc="right", fontsize=9.5, pad=6)
    ax.legend(
        handles=[p_tot, p_qq, p_gg, p_hf],
        loc="upper right",
        frameon=False,
        fontsize=8.4,
        handlelength=1.8,
    )
    _save_pdf(fig, out_name)
    return float(sig.sum()), float(qq.sum()), float(gg.sum()), float(hf.sum())


def main():
    with zipfile.ZipFile(ZIP_PATH) as zf:
        edges_pt2, parsed_pt2 = _load_diphoton(zf, "pt_gamma2.csv")
        sig_pt2, bkg_pt2 = _plot_diphoton_panel(
            edges_pt2,
            parsed_pt2,
            xlabel=r"$p_T^{\gamma_2}$ [GeV]",
            vline_x=20.0,
            vline_label=r"Threshold $p_T^\gamma \geq 20$ GeV",
            out_name="diphoton-subleading-pt",
        )

        edges_ptgg, parsed_ptgg = _load_diphoton(zf, "pt_gg.csv")
        sig_ptgg, bkg_ptgg = _plot_diphoton_panel(
            edges_ptgg,
            parsed_ptgg,
            xlabel=r"$p_T^{\gamma\gamma}$ [GeV]",
            out_name="diphoton-pair-pt",
        )

        edges_mz2, arrays_mz2 = _load_fourlepton(zf, "mZ2.csv")
        sig_mz2, qq_mz2, gg_mz2, hf_mz2 = _plot_fourlepton_panel(
            edges_mz2,
            arrays_mz2,
            xlim=(0.0, 120.0),
            major_tick=20,
            xlabel=r"$m_{Z_2}$ [GeV]",
            ylabel="Expected events / 3 GeV",
            vline_x=12.0,
            vline_label=r"$m_{Z_2} > 12$ GeV",
            out_name="fourlepton-z2-mass",
        )

        edges_dr, arrays_dr = _load_fourlepton(zf, "min_delta_r.csv")
        sig_dr, qq_dr, gg_dr, hf_dr = _plot_fourlepton_panel(
            edges_dr,
            arrays_dr,
            xlim=(0.0, 3.0),
            major_tick=0.5,
            xlabel=r"$\min\Delta R_{\ell\ell}$",
            ylabel="Expected events / 0.1",
            out_name="fourlepton-min-dr",
        )

    # Cross sections summed over the regular bins of the released histograms, in fb.
    diphoton_rates = np.array([sig_pt2, sig_ptgg, bkg_pt2, bkg_ptgg]) / LUMINOSITY_FB_INV
    np.testing.assert_allclose(diphoton_rates, [168.92636, 168.92636, 357792.53, 357792.27], rtol=1e-6)
    fourlepton_rates = np.array([sig_mz2, sig_dr, qq_mz2, gg_mz2, hf_mz2, hf_dr]) / LUMINOSITY_FB_INV
    np.testing.assert_allclose(fourlepton_rates, [2.293221, 2.293221, 4.927436, .1871192, 0., 0.], rtol=1e-6)
    print(f"Diphoton totals: signal={sig_pt2:.2f}, background={bkg_pt2:.1f}")
    print(f"Four-lepton totals: signal={sig_mz2:.3f}, qq={qq_mz2:.3f}, gg={gg_mz2:.3f}, hf={hf_mz2:.1f}")


if __name__ == "__main__":
    main()
