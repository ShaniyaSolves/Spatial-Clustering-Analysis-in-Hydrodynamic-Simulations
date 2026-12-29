"""Load Illustris mergers and galaxies, and apply the snapshot and mass cuts."""
import h5py
import illustris_python as il
import numpy as np

import config as cfg


def load_mergers(data_dir=cfg.DATA_DIR):
    """Read the merger catalog and the z = 0 black holes."""
    with h5py.File(data_dir / "blackhole_mergers.hdf5", "r") as f:
        snapshot = f["snapshot"][()]
        id_out = f["id_out"][()]
        # Column 2 is the mass of the "out" black hole after the merger
        mass = f["details/mass"][:, 2] * (1e10 / cfg.H_ILLUSTRIS)

    bh = il.snapshot.loadSubset(str(data_dir), cfg.FINAL_SNAPSHOT, "bhs",
                                ["ParticleIDs", "Coordinates"])
    return dict(snapshot=snapshot, id_out=id_out, mass=mass,
                bh_id=bh["ParticleIDs"], bh_pos=bh["Coordinates"])


def select_mergers(mergers, snap_min, snap_max):
    """Return merger positions in Mpc/h.

    A merger remnant keeps the ID of the "out" black hole, so each remnant is
    matched by ID to a z = 0 black hole and given that black hole's position.
    """
    keep = ((mergers["snapshot"] >= snap_min) & (mergers["snapshot"] <= snap_max)
            & (mergers["mass"] > cfg.MERGER_MASS_MIN)
            & (mergers["mass"] < cfg.MERGER_MASS_MAX))
    matched = np.isin(mergers["bh_id"], mergers["id_out"][keep])
    return mergers["bh_pos"][matched] * 1e-3


def load_galaxies(snap_min, snap_max, data_dir=cfg.DATA_DIR, all_files=False):
    """Return positions (Mpc/h) of galaxies that pass the mass cut.

    Snapshots snap_min to snap_max - 1 are stacked. Mass is SubhaloMassInHalfRad.
    all_files=False reads only the first file of each group catalog.
    all_files=True reads every file.
    """
    selected = []
    for snap in range(snap_min, snap_max):
        folder = data_dir / f"groups_{snap}"
        if not folder.exists():
            folder = data_dir / f"groups_{snap:03d}"
        n_files = 1
        if all_files:
            with h5py.File(folder / f"groups_{snap:03d}.0.hdf5", "r") as f:
                n_files = int(f["Header"].attrs["NumFiles"])
        for i in range(n_files):
            with h5py.File(folder / f"groups_{snap:03d}.{i}.hdf5", "r") as f:
                if "Subhalo/SubhaloPos" not in f:
                    continue
                pos = f["Subhalo/SubhaloPos"][()]
                mass = f["Subhalo/SubhaloMassInHalfRad"][()] * 1e10 / cfg.H_ILLUSTRIS
            keep = (mass > cfg.GALAXY_MASS_MIN) & (mass <= cfg.GALAXY_MASS_MAX)
            selected.append(pos[keep])
    return np.concatenate(selected) * 1e-3
