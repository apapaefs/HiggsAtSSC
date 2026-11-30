"""Two-channel mass scan used by make_spectra.py."""
import json

import numpy as np
from scipy.stats import norm, poisson

from tagged_scan import ANCHOR, Inputs, fixed_reach
from combined import Experiment, physical_cells
from likelihood import ALPHA, joint_power
from scan import MASSES, score_field


def load_inputs(discovery):
    grid = discovery / "mass_scan/gem_range"
    associated = json.loads((grid / "lepton_tag/signal/direct.json").read_text())
    photons = Inputs(associated=(np.asarray(associated["mass_edges_gev"]),
                                 np.asarray(associated["inclusive_spectrum_fb_per_bin"])))
    four = json.loads((grid.parent / "fourlepton.json").read_text())
    return photons, four


class InclusiveFourExperiment(Experiment):
    """Inclusive diphoton Gaussian field plus one four-lepton Poisson count at each mass."""

    def __init__(self, photons, four, exposure):
        self.lumi, self.masses, self.anchor = exposure, MASSES, ANCHOR
        self.strength = np.sqrt(photons.fixed.q(exposure))
        self.field, self.response, _ = score_field(
            photons.weights, photons.background, photons.cov, photons.signal, exposure, ANCHOR
        )
        edges = np.asarray(four["edges_gev"])
        active = (MASSES >= 110.) & (MASSES <= 135.)
        self.start = np.zeros(len(MASSES), dtype=int)
        self.stop = np.zeros(len(MASSES), dtype=int)
        self.start[active] = np.searchsorted(edges, MASSES[active] - 5.)
        self.stop[active] = np.searchsorted(edges, MASSES[active] + 5.)
        np.testing.assert_allclose(edges[self.start[active]], MASSES[active] - 5.)
        np.testing.assert_allclose(edges[self.stop[active]], MASSES[active] + 5.)
        self.bkg = physical_cells(np.array(four["qq_continuum_fb"]) + four["gg_continuum_fb"], edges)
        self.sig = physical_cells(np.array(four["signal_fb"]), edges)
        self.b_window = self.window_counts(self.bkg[None, :])[0]
        self.true_signal = self.window_counts(self.sig[None, :])[0, ANCHOR]
        self.log_weight = np.zeros(len(MASSES))
        self.log_weight[active] = np.log1p(self.true_signal / self.b_window[active])
        self.n = np.arange(1 + int(poisson.isf(1e-16, self.b_window.max() * exposure)))
        self.count_pmfs = poisson.pmf(self.n, self.b_window[:, None] * exposure)
        self.count_scores = self.log_weight[:, None] * self.n


def crossing(photons, four, target, toys, seed):
    ref = InclusiveFourExperiment(photons, four, 1.)
    signal, background = ref.true_signal, ref.b_window[ANCHOR]
    local = fixed_reach(photons, signal, background, target, ALPHA)
    upper = fixed_reach(photons, signal, background, target, ALPHA / len(MASSES))
    lumi, alpha = .965 * upper, ALPHA / 135.
    for step in range(8):
        exp = InclusiveFourExperiment(photons, four, lumi)
        n = max(4000, toys // 4) if step == 0 else toys
        trials, trials_error = exp.null_trials(alpha, n, seed + 1)
        alpha = ALPHA / trials
        power, power_error, power125, error125 = exp.signal_power(alpha, n, seed + 2)

        def analytic125(exposure):
            return joint_power(photons.fixed.q, exposure, signal, background, alpha=alpha)

        slope = (analytic125(lumi + .05) - analytic125(lumi - .05)) / .1
        correction = (target - power) / slope
        if step and abs(correction) < max(.006, 1.4 * power_error / slope):
            break
        lumi += correction
    else:
        raise RuntimeError("Global power crossing did not converge")
    if not local <= lumi <= upper + .01 or abs(power125 - analytic125(lumi)) > 6 * error125 + 1.e-6:
        raise ValueError("Fixed-mass analytic cross-check failed")
    check, check_error = exp.null_trials(alpha, toys, seed + 3)
    if abs(check - trials) > 6 * np.hypot(check_error, trials_error):
        raise ValueError("Independent global background-tail cross-check failed")
    return dict(target_power=target, luminosity_fb_inverse=lumi, design_months=1.2*lumi,
                exposure_mc_se_from_power=power_error / slope, power=power, power_mc_se=power_error,
                local_z_for_global_five=norm.isf(alpha), effective_trials=trials, trials_mc_se=trials_error,
                independent_global_p=alpha*check, independent_global_p_mc_se=alpha*check_error,
                true_mass_power_toys=power125, true_mass_power_mc_se=error125,
                true_mass_power_analytic=analytic125(lumi), fixed_125_local_luminosity_fb_inverse=local,
                bonferroni_sufficient_fb_inverse=upper)


def calculate(photons, four, upper, toys=40000, seed=841125):
    crossings = [crossing(photons, four, target, toys, seed + index * 100)
                 for index, target in enumerate((.5, .9))]
    bound = [fixed_reach(photons, upper["signal_fb"], upper["background_fb"], row["target_power"],
                         ALPHA / len(MASSES)) for row in crossings]
    for row, sufficient in zip(crossings, bound):
        row["heavy_flavour_upper_bonferroni_sufficient_fb_inverse"] = sufficient
    return dict(true_mass_gev=125., step_gev=.5, inclusive_range_gev=[80, 160],
                fourlepton_range_gev=[110, 135], inclusive_signal="ggF, WH and ttH",
                fourlepton_background="central qq+gg", fourlepton_upper_background_fb=upper["background_fb"],
                design_fb_inverse_per_year=10.,
                toys=toys, seed=seed, crossings=crossings)
