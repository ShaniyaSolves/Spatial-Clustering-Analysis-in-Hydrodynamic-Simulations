"""Settings used in the analysis. Change values here, not in the notebooks."""
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "Illustris"
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"

BOX_SIZE = 75.0        # Mpc/h
H_ILLUSTRIS = 0.704    # Hubble parameter used to convert masses to Msun
FINAL_SNAPSHOT = 135   # z = 0

# snap_min and snap_max: mergers use both ends, galaxies stop at snap_max - 1.
# z_rep: representative redshift for the LISA localization test.
# paper_*: sample sizes (Table 1) and power-law slopes (Section 3) in the paper.
REDSHIFT_BINS = {
    "redshift1": dict(snap_min=120, snap_max=135, z_rep=0.10, label="z = 0.00 - 0.20",
                      paper_mergers=1631, paper_galaxies=425245,
                      paper_gamma_merger=1.70, paper_gamma_galaxy=1.75),
    "redshift2": dict(snap_min=105, snap_max=120, z_rep=0.33, label="z = 0.20 - 0.46",
                      paper_mergers=1654, paper_galaxies=441553,
                      paper_gamma_merger=1.66, paper_gamma_galaxy=1.65),
    "redshift3": dict(snap_min=90, snap_max=105, z_rep=0.65, label="z = 0.46 - 0.85",
                      paper_mergers=1585, paper_galaxies=453537,
                      paper_gamma_merger=1.63, paper_gamma_galaxy=1.56),
    "redshift4": dict(snap_min=68, snap_max=90, z_rep=1.40, label="z = 0.85 - 2.00",
                      paper_mergers=1633, paper_galaxies=636396,
                      paper_gamma_merger=1.71, paper_gamma_galaxy=1.51),
}

# Mass cuts in solar masses
MERGER_MASS_MIN, MERGER_MASS_MAX = 0.0, 1e8
GALAXY_MASS_MIN, GALAXY_MASS_MAX = 1e9, 10**12.5

# Two-point correlation function
R_MIN, R_MAX, N_BINS = 1.0, 20.0, 20    # Mpc/h
R_EDGES = np.linspace(R_MIN, R_MAX, N_BINS + 1)
FIT_R_MAX = 10.0                        # Mpc/h, largest separation in power-law fit

# Error estimates
N_BOOTSTRAP = 5
N_LISA_REALIZATIONS = 50
SEED = 42

# LISA sky areas in square degrees
LISA_SKY_AREAS = {"best": 0.1, "mod": 1.0}
