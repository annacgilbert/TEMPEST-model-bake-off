# mdtrack

A small 3D molecular-dynamics code that generates synthetic particle trajectories, with every force known, for testing particle-tracking, linking and force-inference pipelines. Particles interact through Lennard-Jones or Yukawa potentials, are carried by a prescribed background flow, and are thermalized by a Langevin bath acting in the frame of that flow. Boundaries are open, with an optional confining tube along the flow.

The full manual is `docs/manual.pdf`.

## Requirements

Python 3.11 or newer and NumPy. Movies also need Matplotlib and `ffmpeg` on the path. Nothing needs to be installed or compiled.

## Quick start

```
python mdtrack.py                                         # built-in defaults
python mdtrack.py --config examples/tube_poiseuille.toml  # from an input file
python mdtrack.py --config examples/tube_poiseuille.toml --T 0.6 --out cooler
python make_movie.py tube_poiseuille.npz                  # render an mp4
python check.py                                           # validation tests (~20 s)
python mdtrack.py --help                                  # every parameter
```

Parameters come from three layers, each overriding the one before: built-in defaults (the `Params` class in `mdtrack.py`), a TOML input file (`--config`), and command-line flags. Each run writes `<out>.npz` (positions, velocities, pair and wall forces, flow velocity, particle IDs, temperature, energy, parameters) and `<out>.params.json`.

## Contents

| Path | Contents |
|---|---|
| `mdtrack.py` | The simulation code |
| `make_movie.py` | Movie renderer (3D view and x–y projection) |
| `check.py` | Validation tests |
| `examples/` | Four input files: `free_hot`, `free_cold`, `tube_poiseuille`, `yukawa_tube` |
| `example_output/` | Data, parameter records and movies for the four examples |
| `docs/` | Manual (PDF and LaTeX source) |
