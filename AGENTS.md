# AGENTS.md

## Mission

Build reproducible mathematical and computational tests of closure across
microscopic, kinetic, fluid, and turbulent scales.

The active benchmark (`model-bakeoff/`) is the heat-flux closure benchmark:
one 1D1V Vlasov–Lenard–Bernstein kinetic ground truth, its exact density,
momentum, and energy moments, and the electron heat flux `q` as the only
closure. Analytic, nonlocal, moment, memory, and learned closures compete
through one interface (`moments3.Closure`) and are scored a priori on `q` and
a posteriori on `T(x,t)`. Later rounds add one closure at a time (anisotropy,
ions, Coulomb tails, non-ideal physics).

The earlier multi-track design (hard particles to Boltzmann, nonlinear waves
to wave kinetics, dusty plasma, supernova, and solution-surrogate families
such as PINNs, neural operators, and world models as ranked candidates) is a
long-range program, not the plan of record. Its documents are marked as such.

## Scientific principles

1. Identify the exact hierarchy, limiting process, retained state, discarded
   information, and closure defect for every scale transition.
2. Distinguish equation information, paired solution data, trajectory data,
   ensemble statistics, cumulants, interaction histories, closure targets,
   structural assumptions, and control or action labels.
3. Never allow test or out-of-distribution cases to influence normalization,
   hyperparameter selection, or training.
4. Report failures and nonconverged runs; never silently discard them.
5. Compare methods at matched data budgets and matched compute budgets.
6. Preserve physical units and document every nondimensionalization.
7. Test conservation, stability, realizability, and long-rollout behavior, not
   only pointwise prediction error.
8. Verify the reference codes against exact results (linear theory,
   conservation, convergence) before any closure is scored, and include
   theorem-faithful canonical tests before adapting a mathematical closure
   construction to new physics.
9. Quantify discretization error (of the ground truth and of the reduced
   solver separately), ensemble-estimation error where ensembles are used,
   asymptotic-limit error, and closure or learned model-form error separately.
10. Require augmented closures to recover their trusted kinetic or fluid limit
    in the appropriate asymptotic regime.

## Engineering principles

1. Every bake-off entry implements the common closure interface
   (`moments3.Closure`); learned entries also record how they were trained.
2. Set and record all random seeds wherever randomness is used. The Round 1
   reference codes are deterministic.
3. Run the numerical and physics gates before any closure is scored and before
   large training runs.
4. Generate report tables and figures from saved machine-readable output, not
   from numbers copied by hand.
5. Outputs, gates, and run parameters follow the conventions of the project
   being worked on. The bake-off's are in the next section.
   `hani-to-algorithms/` keeps its own: one results directory per check, a JSON
   metrics file, and no overwriting of an existing results directory.
6. Prefer reusable Python modules over logic embedded only in notebooks.
7. Treat ground-truth snapshots, hidden test cases, and (where used) ensemble
   definitions, projected cumulants, interaction histories, and estimator
   uncertainty as versioned data products.
8. Keep the classical reduced operator explicit; learned models should supply
   only an identified unresolved correction unless an experiment is explicitly
   designated as a black-box control. Black-box controls are not ranked.
9. Keep the Round 1 reference codes in `model-bakeoff/code/` as delivered;
   record any change to them, and its reason, in `DECISIONS.md`.

## Bake-off conventions (Round 1)

These are the conventions of the closure-sprint reference codes. They are the
working rules for `model-bakeoff/`.

**Parameters.** A run is specified by its driver script, its command-line
arguments, and the code revision. Problem parameters live in the driver (for
example the `P` dictionary in `hotspot.py`). There are no separate
configuration files. A new problem or variant is a new driver or a new
argument, not an edit to shared defaults.

**Outputs.** Drivers are run from inside `model-bakeoff/code/`. They write
pickles to `model-bakeoff/data/` and figures to `model-bakeoff/figs/`. File
names carry the run parameters where the driver varies them
(`hotspot_<field>_<Nx>_<Nv>_<dt>.pkl`). Each pickle holds the grids, the truth
snapshots, the closure runs, and the parameters. Re-running a driver with the
same arguments replaces its file. Pickles and figures are generated products:
they are git-ignored and are rebuilt from the drivers.

**Gates.** Gates are scripts (`test_gates.py`, `gate_linear.py`, `conv.py`)
that print the measured value next to the exact one. The person running them
compares the output with the reference table in Section 8 of
`model-bakeoff/docs/heat_flux_closure_benchmark.md`. A gate that does not
reproduce its reference value is reported, with the printed output, before any
score is quoted.

**Scores.** The score table is printed by `make_figs.py` from the saved
pickles. A reported score states the driver, its arguments, and the code
revision that produced it.

**Failures.** A closure run that fails stays in the output and is reported as
a failure with the time at which it failed.

## Repository layout

The repository holds three independent projects (`model-bakeoff/`,
`hani-to-algorithms/`, `burton-sprint/`) and a `shared/` folder of common
references. Each project has its own package, tests, and `pyproject.toml`;
projects do not import one another's code.

In `model-bakeoff/`, the Round 1 reference codes are in `code/` and the design
is `docs/heat_flux_closure_benchmark.md`. The package scaffold in
`src/tempest_bakeoff/` is a placeholder and is not used by Round 1.

## Workflow

For substantial changes:

1. Read `model-bakeoff/docs/DECISIONS.md` and the `README.md` of the project
   being changed. For the bake-off, also read
   `model-bakeoff/docs/heat_flux_closure_benchmark.md` and
   `model-bakeoff/code/README.md`. `shared/docs/PROJECT_BRIEF.md` and
   `shared/docs/mathematical_closure_program.md` give the long-range
   background.
2. Produce or update a written plan before implementation.
3. Make the smallest coherent implementation.
4. Run unit tests and at least one inexpensive end-to-end smoke test.
5. Record commands, configuration, runtime, and results.
6. Update documentation when an interface or scientific assumption changes.

## Definition of done

A closure entry or model implementation is not done until:

- the gates reproduce their reference values;
- it runs every public problem to the end, or its failure is reported;
- its output is saved by the driver that produced it, and its scores are
  printed from that saved output;
- numerical error (and ensemble uncertainty, where ensembles are used) is
  separated from closure or model error;
- claimed scale limits and classical-limit recovery (Fourier as `kλ → 0` in
  Round 1) have been tested;
- an a posteriori run inside the reduced solver accompanies any a priori
  closure-target test;
- failures are handled and reported;
- the relevant documentation is updated; and
- the result can be reproduced from a clean environment.
