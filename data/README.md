# Data

The simulation files are too large for GitHub. Download them from the [Illustris data page](https://www.illustris-project.org/data/) (free account required).

From **Illustris-3**, get:

1. The black hole mergers file, `blackhole_mergers.hdf5`
2. Snapshot 135 (only the black hole particles are used)
3. Group catalogs for snapshots 68 to 134

Arrange them like this:

```
data/Illustris/
├── blackhole_mergers.hdf5
├── snapdir_135/
│   └── snap_135.*.hdf5
├── groups_68/
│   └── groups_068.*.hdf5
├── ...
└── groups_134/
    └── groups_134.*.hdf5
```

Folder names with a leading zero (`groups_068/`) also work.
