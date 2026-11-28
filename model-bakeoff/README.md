# TEMPEST Model Bake-Off

A reproducible benchmark for closure models. The active round asks one
question: given the exact fluid equations of a kinetic plasma model, how well
does a candidate closure supply the one missing term, the electron heat flux?

## Round 1: the heat-flux closure benchmark

Everyone shares one kinetic equation, the 1D1V Vlasov–Lenard–Bernstein
(Dougherty) model for electrons on immobile ions. Its density, momentum, and
energy moments are exact, so the fluid model has a single unknown, the heat
flux `q`. An entry is a Python class that returns `q` from the fluid state
`(n, u, T, E)`; it never sees the distribution function.

Entries are scored three ways, reported separately:

1. a priori: error in `q` on ground-truth snapshots;
2. a posteriori: error in `T(x,t)` after the closure is run inside the fluid
   solver, on a linear relaxation problem and a heated hot spot (with and
   without the electric field);
3. cost relative to Fourier's law.

Hidden test cases decide the ranking. Analytic, nonlocal, moment, memory, and
learned closures are all admissible and are ranked together because they
approximate the same object.

The design is in
[`docs/heat_flux_closure_benchmark.md`](docs/heat_flux_closure_benchmark.md).
The reference codes and their own README are in [`code/`](code/). The sprint
deck is `../shared/references/The_Heat_Flux_Closure_Sprint.pdf`.

## Earlier design

Before the reference codes existed, the bake-off was designed as a two-layer
program: theorem-faithful canonical systems (hard particles to Boltzmann,
nonlinear waves to wave kinetics, Boltzmann to fluid) and two application
profiles (a dusty-plasma ladder and a supernova 3D-to-1D closure). Those
documents remain in `docs/` as the long-range program and are marked as not
active. Section 11 of the design document says what was kept, what was
deferred, and what moved to `../hani-to-algorithms/`.

## Repository map

- `code/`: the Round 1 reference codes (kinetic ground truth, 3-moment
  harness, baseline closures, gates, figures), kept as delivered.
- `docs/`: the active design (`heat_flux_closure_benchmark.md`), the decision
  log, and the earlier long-range design documents.
- `../shared/`: TEMPEST-wide material used by all three projects: the proposal
  and background sources (`references/`), the project brief and mathematical
  closure program (`docs/`), and the talk deck (`presentations/`).
- `data/`: pickles written by the drivers in `code/` (generated, git-ignored).
- `figs/`: figures written by `code/make_figs.py` (generated, git-ignored).
- `configs/`, `results/`, `scripts/`, `tests/`, `src/tempest_bakeoff/`,
  `notebooks/`: scaffold from the earlier design; placeholders, not used by
  Round 1.

The working conventions for parameters, outputs, gates, and scores are in
`../AGENTS.md` under "Bake-off conventions (Round 1)".

Sibling projects in this repository: [`../hani-to-algorithms/`](../hani-to-algorithms/)
(proof-guided program translating Hani's cumulants, time layers, molecules,
and gardens into computational diagnostics) and
[`../burton-sprint/`](../burton-sprint/) (dusty-plasma image-stack sprint).

## Workflow

1. Read `docs/heat_flux_closure_benchmark.md` and `code/README.md`.
2. Run the gates in `code/` before trusting any score (`test_gates.py`,
   `gate_linear.py`).
3. Write a closure against `moments3.Closure`; compare it with the baselines
   in `closures.py` on the public problems.
4. Record binding choices in `docs/DECISIONS.md`. The open items that must be
   settled before launch are listed in Section 9 of the design document.

The reference codes need Python 3 with NumPy, SciPy, and Matplotlib, and run
from inside `code/`.

## Development setup

```bash
cd model-bakeoff
python -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[dev]'
pytest
```

The package, its tests, and the command-line scripts in `scripts/` are
placeholders. They do not exercise the Round 1 codes.
