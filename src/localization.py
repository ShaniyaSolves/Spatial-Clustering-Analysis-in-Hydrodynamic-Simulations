"""Effect of LISA sky localization error on the merger correlation function."""
import astropy.units as u
import numpy as np
from astropy.cosmology import Planck15

import config as cfg
from clustering import compute_xi


def transverse_sigma(sky_area_deg2, z):
    """Transverse position error in comoving Mpc for a circular sky area."""
    sigma_angle = np.sqrt(sky_area_deg2 * (np.pi / 180) ** 2 / np.pi)  # radians
    return sigma_angle * Planck15.comoving_distance(z).to(u.Mpc).value


def smeared_xi(pos, sky_area_deg2, z, n_realizations=cfg.N_LISA_REALIZATIONS,
               seed=cfg.SEED, use_h_units=False):
    """Scatter x and y (the sky plane), keep z fixed, and recompute xi.

    use_h_units=False adds sigma in Mpc to positions in Mpc/h.
    use_h_units=True first converts sigma to Mpc/h.
    Returns (mean, 2.5th percentile, 97.5th percentile).
    """
    sigma = transverse_sigma(sky_area_deg2, z)
    if use_h_units:
        sigma *= Planck15.h
    rng = np.random.RandomState(seed)
    runs = []
    for _ in range(n_realizations):
        smeared = pos.astype(np.float64)
        for axis in (0, 1):
            smeared[:, axis] = (smeared[:, axis]
                                + rng.normal(0, sigma, len(pos))) % cfg.BOX_SIZE
        runs.append(compute_xi(smeared))
    return np.mean(runs, axis=0), *np.percentile(runs, [2.5, 97.5], axis=0)
