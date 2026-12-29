"""Two-point correlation function, bootstrap errors, power-law fit, and bias ratio."""
import os

import numpy as np
from Corrfunc.theory import xi as corrfunc_xi
from scipy.optimize import curve_fit

import config as cfg

R_CENTERS = 0.5 * (cfg.R_EDGES[1:] + cfg.R_EDGES[:-1])


def compute_xi(pos, nthreads=None):
    """Correlation function of positions (N, 3) in Mpc/h in a periodic box."""
    # float64 and isa="fallback" avoid crashes seen with some Corrfunc builds
    x, y, z = (np.ascontiguousarray(pos[:, i], dtype=np.float64) for i in range(3))
    result = corrfunc_xi(cfg.BOX_SIZE, nthreads or os.cpu_count(), cfg.R_EDGES,
                         x, y, z, isa="fallback")
    return result["xi"]


def bootstrap_xi(pos, n_samples=cfg.N_BOOTSTRAP, seed=cfg.SEED):
    """Resample objects with replacement. Returns (std, 2.5th, 97.5th percentile)."""
    rng = np.random.RandomState(seed)
    samples = np.array([
        compute_xi(pos[rng.choice(len(pos), size=len(pos), replace=True)])
        for _ in range(n_samples)
    ])
    return samples.std(axis=0), *np.percentile(samples, [2.5, 97.5], axis=0)


def fit_power_law(xi):
    """Fit xi(r) = (r / r0)^-gamma in log space. Returns gamma, its error, and r0."""
    mask = R_CENTERS <= cfg.FIT_R_MAX
    popt, pcov = curve_fit(lambda logr, a, slope: a + slope * logr,
                           np.log10(R_CENTERS[mask]), np.log10(xi[mask]))
    gamma = abs(popt[1])
    return gamma, np.sqrt(pcov[1, 1]), 10 ** (popt[0] / gamma)


def ratio_with_error(xi_a, err_a, xi_b, err_b):
    """Ratio xi_a / xi_b and its propagated error."""
    ratio = xi_a / xi_b
    return ratio, ratio * np.sqrt((err_a / xi_a) ** 2 + (err_b / xi_b) ** 2)


def analyze_bin(merger_pos, galaxy_pos):
    """Run the full clustering measurement for one redshift bin."""
    out = dict(r=R_CENTERS)
    for name, pos in (("merger", merger_pos), ("galaxy", galaxy_pos)):
        xi = compute_xi(pos)
        err, lower, upper = bootstrap_xi(pos)
        gamma, gamma_err, r0 = fit_power_law(xi)
        out.update({f"{name}_xi": xi, f"{name}_err": err, f"{name}_lower": lower,
                    f"{name}_upper": upper, f"{name}_gamma": gamma,
                    f"{name}_gamma_err": gamma_err, f"{name}_r0": r0})
    out["ratio"], out["ratio_err"] = ratio_with_error(
        out["merger_xi"], out["merger_err"], out["galaxy_xi"], out["galaxy_err"])
    return out
