# Data directory

The drivers in `../code/` write their pickles here (`gate_linear.pkl`,
`fluid_linear.pkl`, `hotspot_<field>_<Nx>_<Nv>_<dt>.pkl`). Each pickle holds
the grids, the truth snapshots, the closure runs, and the run parameters.

The pickles are generated products. They are git-ignored, replaced when a
driver is re-run with the same arguments, and rebuilt by running the drivers.

The `raw/`, `processed/`, and `manifests/` subfolders are scaffold from the
earlier design and are not used by Round 1.
