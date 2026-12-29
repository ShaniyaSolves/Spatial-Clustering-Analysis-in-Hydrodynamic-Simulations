"""Figures for the paper."""
import healpy as hp
import matplotlib.pyplot as plt
import numpy as np

import config as cfg
from clustering import ratio_with_error


def _line(ax, r, y, lower, upper, color, label, marker="o", band=None, alpha=0.4):
    ax.plot(r, y, f"{marker}-", color=color, linewidth=2.5, label=label)
    ax.fill_between(r, lower, upper, color=band or color, alpha=alpha)


def _style(ax, text, ylabel=None, xlabel=True):
    ax.set(xscale="log", yscale="log", xlim=(1, 20), ylim=(1e-1, 1e2))
    ax.tick_params(axis="both", labelsize=16)
    ax.grid(True, alpha=0.4)
    ax.text(0.05, 0.95, text, transform=ax.transAxes, fontsize=14, va="top")
    if xlabel:
        ax.set_xlabel(r"r [$h^{-1}$ Mpc]", fontsize=18)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=18)


def _grid(results, draw, ylabel):
    fig, axes = plt.subplots(2, 2, figsize=(14, 12), sharex=True, sharey=True)
    for i, (ax, (name, d)) in enumerate(zip(axes.flat, results.items())):
        draw(ax, d)
        _style(ax, cfg.REDSHIFT_BINS[name]["label"],
               ylabel if i % 2 == 0 else None, xlabel=i >= 2)
        ax.legend(fontsize=12, loc="upper right")
    fig.subplots_adjust(hspace=0.05, wspace=0.05)
    return fig


def plot_correlation_grid(results):
    """Merger and galaxy correlation functions in the four redshift bins."""
    def draw(ax, d):
        r_fit = np.linspace(1, 20, 100)
        for name, label, color, band, fit in (
                ("merger", "MBBH Mergers", "blue", "cornflowerblue", "navy"),
                ("galaxy", "Galaxies", "red", "lightsalmon", "darkred")):
            _line(ax, d["r"], d[f"{name}_xi"], d[f"{name}_lower"], d[f"{name}_upper"],
                  color, label, band=band)
            g, e, r0 = (float(d[f"{name}_{k}"]) for k in ("gamma", "gamma_err", "r0"))
            ax.plot(r_fit, (r0 / r_fit) ** g, "--", color=fit, linewidth=1.5,
                    label=fr"{name.title()} fit $\gamma={g:.2f}\pm{e:.2f}$")
    return _grid(results, draw, r"$\xi$(r)")


def plot_bias_grid(results):
    """Merger / galaxy ratio in the four redshift bins."""
    def draw(ax, d):
        _line(ax, d["r"], d["ratio"], d["ratio"] - d["ratio_err"],
              d["ratio"] + d["ratio_err"], "purple", "MBBH Mergers / Galaxies", alpha=0.3)
        ax.axhline(1, color="black", linestyle="--", linewidth=1.5, label="Bias = 1")
    return _grid(results, draw, r"$\xi_{ratio}(r)$")


LISA_STYLE = {"best": ("seagreen", "D"), "mod": ("#E69F00", "^")}


def plot_lisa_correlation(d, lisa, label):
    """Correlation functions with and without LISA localization error."""
    fig, ax = plt.subplots(figsize=(10, 8))
    _line(ax, d["r"], d["merger_xi"], d["merger_lower"], d["merger_upper"], "blue",
          "MBBH Mergers (True Positions)", band="cornflowerblue")
    for case, (color, marker) in LISA_STYLE.items():
        _line(ax, d["r"], lisa[f"{case}_xi"], lisa[f"{case}_lower"], lisa[f"{case}_upper"],
              color, fr"Transverse only ({float(lisa[f'{case}_area'])} deg$^2$, "
              fr"$\sigma_\perp$={float(lisa[f'{case}_sigma']):.1f} Mpc)", marker, alpha=0.2)
    _line(ax, d["r"], d["galaxy_xi"], d["galaxy_lower"], d["galaxy_upper"], "red",
          "Galaxies", band="lightsalmon")
    _style(ax, label, r"$\xi$(r)")
    ax.legend(fontsize=13)
    fig.tight_layout()
    return fig


def plot_lisa_bias(d, lisa, label):
    """Bias ratio with and without LISA localization error."""
    fig, ax = plt.subplots(figsize=(10, 8))
    _line(ax, d["r"], d["ratio"], d["ratio"] - d["ratio_err"], d["ratio"] + d["ratio_err"],
          "blue", "True Positions / Galaxies", alpha=0.2)
    for case, (color, marker) in LISA_STYLE.items():
        half_width = (lisa[f"{case}_upper"] - lisa[f"{case}_lower"]) / 2
        ratio, err = ratio_with_error(lisa[f"{case}_xi"], half_width,
                                      d["galaxy_xi"], d["galaxy_err"])
        _line(ax, d["r"], ratio, ratio - err, ratio + err, color,
              fr"{float(lisa[f'{case}_area'])} deg$^2$ / Galaxies", marker, alpha=0.2)
    ax.axhline(1, color="black", linestyle="--", linewidth=1.5, label="Bias = 1")
    _style(ax, label, r"$\xi_{ratio}(r)$")
    ax.legend(fontsize=12, loc="upper right")
    fig.tight_layout()
    return fig


def plot_sky_map(bh_pos, merger_pos, title, nside=80):
    """All z = 0 black holes (map) and mergers (red), seen from the box center."""
    def lon_lat(pos):
        x, y, z = (pos - cfg.BOX_SIZE / 2).T
        r = np.sqrt(x**2 + y**2 + z**2)
        return np.degrees(np.arctan2(y, x)), 90 - np.degrees(np.arccos(z / r))

    lon, lat = lon_lat(bh_pos)
    counts = np.bincount(hp.ang2pix(nside, lon, lat, lonlat=True),
                         minlength=hp.nside2npix(nside))
    hp.mollview(np.log10(counts + 1), title=title)
    hp.projscatter(*lon_lat(merger_pos), lonlat=True, c="red", s=2)
    return plt.gcf()
