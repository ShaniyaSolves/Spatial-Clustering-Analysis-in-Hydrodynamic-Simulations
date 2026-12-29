# Spatial Clustering Analysis in Hydrodynamic Simulations

**Question:** Do two very different groups of objects follow the same spatial pattern, and can the rare group stand in for the common one?

**Approach:** A Python pipeline that filters 1.9M+ records, measures how each group clusters in 3D, and tests how well the result holds up when positions are uncertain.

**Result:** The rare group follows the same overall pattern but clusters up to 2x more strongly. The signal survives small position errors but not large ones.

**Skills:** Python, spatial statistics, bootstrap resampling, Monte Carlo simulation, curve fitting, data visualization

![Clustering strength of black hole mergers and galaxies in four time periods](figures/figure1.jpg)

*Clustering strength vs. distance for the rare group (black hole mergers, blue) and the common group (galaxies, red). Higher means more tightly clustered. Figure 1 from [Jarrett et al. 2026](https://doi.org/10.3847/1538-4357/ae6fa2), CC BY 4.0.*

## The science

Do massive black hole mergers cluster the same way galaxies do? This code measures the two-point correlation function of both in the Illustris-3 simulation and compares them from z = 0 to z = 2.

Code for **Jarrett, Holley-Bockelmann & Scherrer (2026)**, *Comparing the Spatial Correlation of Binary Black Hole Mergers to Large-scale Structure through the Illustris Simulation*, The Astrophysical Journal, 1004, 251. [Paper](https://doi.org/10.3847/1538-4357/ae6fa2) | [arXiv](https://arxiv.org/abs/2507.11813)

## Main results

- Mergers cluster more strongly than galaxies at separations below 10 Mpc/h, especially at higher redshift.
- The merger-to-galaxy ratio grows from about 1.1 at z = 0 to 0.20 to about 2.0 at z = 0.85 to 2.00, and stays roughly flat with separation.
- A LISA sky error of 0.1 square degrees keeps the clustering signal. An error of 1.0 square degrees washes it out at small scales.

| Redshift | Mergers | Galaxies | Merger slope | Galaxy slope |
|---|---|---|---|---|
| 0.00 to 0.20 | 1,631 | 425,245 | 1.70 ± 0.07 | 1.75 ± 0.04 |
| 0.20 to 0.46 | 1,654 | 441,553 | 1.66 ± 0.04 | 1.65 ± 0.04 |
| 0.46 to 0.85 | 1,585 | 453,537 | 1.63 ± 0.04 | 1.56 ± 0.04 |
| 0.85 to 2.00 | 1,633 | 636,396 | 1.71 ± 0.06 | 1.51 ± 0.04 |

## What's here

| Path | What it does |
|---|---|
| `notebooks/01_correlation_functions.ipynb` | Measures clustering in four redshift bins, plus a sky map |
| `notebooks/02_lisa_localization.ipynb` | Tests the effect of LISA sky position error |
| `notebooks/03_figures.ipynb` | Makes Figures 1 to 3 |
| `src/config.py` | All settings: redshift bins, mass cuts, separation bins |
| `src/data.py` | Loads Illustris data and applies the cuts |
| `src/clustering.py` | Correlation function, bootstrap errors, power-law fit, bias ratio |
| `src/localization.py` | LISA position error model |
| `src/plotting.py` | Figure code |
| `data/` | Where the Illustris files go ([instructions](data/README.md)) |
| `results/`, `figures/` | Output |

## Setup

Corrfunc needs a C compiler and the [GSL](https://www.gnu.org/software/gsl/) library. Install GSL first (`brew install gsl` on Mac, `sudo apt install libgsl-dev` on Ubuntu).

```bash
git clone https://github.com/ShaniyaSolves/Spatial-Clustering-Analysis-in-Hydrodynamic-Simulations.git
cd Spatial-Clustering-Analysis-in-Hydrodynamic-Simulations
pip install -r requirements.txt
```

Then download the data as described in [`data/README.md`](data/README.md).

## Run

Open Jupyter from the `notebooks/` folder and run the notebooks in order: 01, 02, 03.

## Method

| Step | Choice |
|---|---|
| Simulation | Illustris-3, 75 Mpc/h box |
| Redshift bins | 0 to 0.20, 0.20 to 0.46, 0.46 to 0.85, 0.85 to 2.00 |
| Mergers | Remnant mass below 10^8 Msun, placed at the remnant's z = 0 position |
| Galaxies | `SubhaloMassInHalfRad` from 10^9 to 10^12.5 Msun, snapshots in each bin stacked |
| Correlation function | [Corrfunc](https://github.com/manodeep/Corrfunc), 20 linear bins from 1 to 20 Mpc/h |
| Errors | Bootstrap resampling, approximate (`N_BOOTSTRAP` in `src/config.py`) |
| Power-law fit | (r/r0)^-gamma, bins centered below 10 Mpc/h |
| LISA test | Positions scattered in the sky plane for 0.1 and 1.0 square degrees, z = 0 to 0.20 only |

## Citation

If you use this code, please cite the paper:

```bibtex
@article{Jarrett2026,
  title   = {Comparing the Spatial Correlation of Binary Black Hole Mergers to Large-scale Structure through the Illustris Simulation},
  author  = {Jarrett, Shaniya M. and Holley-Bockelmann, Kelly and Scherrer, Robert J.},
  journal = {The Astrophysical Journal},
  volume  = {1004},
  pages   = {251},
  year    = {2026},
  doi     = {10.3847/1538-4357/ae6fa2},
  eprint  = {2507.11813},
  archivePrefix = {arXiv}
}
```

Please also cite [Illustris](https://www.illustris-project.org/data/) and [Corrfunc](https://github.com/manodeep/Corrfunc).

## Acknowledgments

Funded by NSF grant 2125764. Thanks to Bill Smith and Manodeep Sinha for guidance on Corrfunc.

## License

MIT. See [LICENSE](LICENSE).
