# Decision Log

Record only binding project decisions here. Proposed ideas belong in the
relevant design document until accepted.

## 2026-08-08 — Repository organization

- Use one Git repository for all model families during benchmark development.
- Use a shared data pipeline, split definitions, metric schema, and plotting
  code to reduce accidental unfairness.
- Keep large generated data and checkpoints out of Git; commit their manifests.
- Treat notebooks as exploratory clients of reusable package code.

## 2026-08-08 — Comparison principles

- Report both matched-information and matched-compute comparisons.
- Keep equation information, observation data, operator data, closure targets,
  structural constraints, and action labels explicit rather than collapsing
  them into a single notion of “training data.”
- Include physical validity, stability, and rollout diagnostics alongside
  pointwise errors.
- Preserve failed and nonconverged runs in the experiment record.

## 2026-08-08 — Mathematical program architecture

- Organize the bake-off in two linked layers: theorem-faithful canonical
  mathematical validation and TEMPEST application profiles.
- Treat connected cumulants, factorization error, interaction histories,
  hierarchy residuals, memory, and asymptotic-limit recovery as first-class
  benchmark objects.
- Begin with specifications and small canonical ensemble benchmarks before
  implementing application-scale ML models.
- Keep classical kinetic and fluid operators as explicit asymptotic anchors;
  learned models should correct identified unresolved terms.
- Require both a priori closure diagnostics and a posteriori embedded-solver
  tests.
- Treat failure of cumulant compressibility, finite-memory sufficiency, or
  cross-application transfer as valid scientific outcomes.

## 2026-08-08 — Proposed application profile

- Use dusty plasma as Application Profile 1, organized as a linked
  effective-interaction, particle-to-kinetic, and kinetic-to-moment ladder.
- Use core-collapse supernovae as Application Profile 2, centered on
  shock-turbulence interaction and the self-consistent transfer of 3D
  turbulence effects into a reduced 1D model.
- Reference simulators, exact closure targets, rollout observables, action
  protocols, and success thresholds remain subject to design-meeting approval.

## 2026-08-09 — Common evaluation harness

- Use a fixed, versioned suite of test problems and forcing regimes for all
  computational closure methods.
- Invoke analytic, learned, and hybrid closures through one common interface.
- Compute accuracy, stability, reliability, and cost metrics through shared
  evaluation code rather than method-specific scoring paths.
- Keep closure science separate from data handling, time integration, scoring,
  and report generation so that a new method implements only the declared
  interface.
- Treat reproducibility and comparison fairness as properties enforced by the
  harness, configurations, manifests, and information budgets.

## 2026-08-31 — Linked experimental pipeline and scorecards

- Organize the bake-off as linked retained-state transitions rather than a flat
  architecture contest: effective interaction discovery,
  particle-to-kinetic reduction, kinetic-to-moment closure, and TEMPEST
  application transfer.
- Preserve Track A as theorem-faithful validation and B1 as a dusty-plasma
  many-body ladder that uses one verified particle ensemble for
  effective-force, kinetic, and moment closure questions.
- Specify B2 as a core-collapse-supernova 3D-to-1D closure profile. Its
  high-fidelity reference, reduced carrier, projection, and application-facing
  metrics require scientific-owner approval before production runs.
- Use wake or field relaxation, density/coupling, and forcing history to test
  when pairwise, many-particle contextual, finite-memory, and collective
  descriptions become necessary.
- Produce target-specific scorecards. Do not collapse force inference,
  solution approximation, operator learning, embedded closure, structured
  dynamics, and world-model rollout into one universal leaderboard.
- Treat diagnostic logic, state-selection rules, structural
  parameterizations, and evaluation procedures as candidates for transfer;
  coefficients, learned weights, states, and theorem assumptions require
  profile-specific validation.

## 2026-11-09 — Three-project repository layout

- Split the repository into three independent projects with top-level
  folders: `model-bakeoff/`, `hani-to-algorithms/`, and `burton-sprint/`.
- Keep TEMPEST-wide material (proposal, literature surveys, project brief,
  mathematical closure program, talk deck) in `shared/`.
- Each project keeps its own package, tests, and `pyproject.toml`; no
  cross-project imports.
- Justin Burton's image stacks are not stored in Git. They will be reached
  through an MCP server specified in `burton-sprint/mcp/SPEC.md`; a few local
  samples may sit in the git-ignored `burton-sprint/data/samples/`.
- This supersedes the 2026-08-08 "shared data pipeline" bullet only in scope:
  that pipeline is shared across model families inside `model-bakeoff/`, not
  across the three projects.

## 2026-11-23 — Burton sprint direction and conduct

- The sprint's question is particle tracking: how well the dust particles
  can be found and followed. Agreed with the Burton lab on 2026-11-11.
- Force inference is out of scope for the sprint; it is the lab's own line
  of work. The pairwise baseline and beyond-pairwise test in the 2026-11-09
  plan are parked. Whether a small version is kept is still open.
- The sprint runs from 2026-11-30 to 2026-12-18 with a checkpoint every
  Friday morning, live or asynchronous.
- The sprint is run as an exercise for its participants. They write the
  code, including the code that fetches the lab's data. The repository
  provides the plan and specification only; nothing is built ahead of the
  sprint by the lead or the lead's agents.
- The lab's data are raw `.cine` video, not TIFF stacks. Each participant
  fetches them from the lab's shared folder with the sprint's own code into
  a local git-ignored cache. The data, the lab's code, and the folder link
  are never committed or redistributed. This amends the 2026-11-09 bullet on
  image stacks.
- Workstream assignments, the tracking tool, and the scorecard contents in
  `burton-sprint/docs/SPRINT_PLAN.md` remain proposals until recorded here.

## 2026-11-28 — Heat-flux closure benchmark is the active design

- The bake-off's active design is the heat-flux closure benchmark implemented
  by the reference codes in `model-bakeoff/code/` and described in
  `docs/heat_flux_closure_benchmark.md`: one 1D1V Vlasov–Lenard–Bernstein
  ground truth, the exact three-moment fluid system, and the heat flux `q` as
  the only closure.
- The earlier multi-track design (Track A canonical systems, B1 dusty plasma,
  B2 supernova, and the linked four-stage pipeline) was preliminary. Its
  documents are retained as the long-range program and are not the plan of
  record. This supersedes the 2026-08-08 "Mathematical program architecture"
  and "Proposed application profile" entries and the 2026-08-31 entry as
  statements of what is being built now.
- Kept from the earlier entries: one common closure interface, both a priori
  and a posteriori tests, separate scorecards with no single averaged score,
  explicit information budgets, and reporting of failed runs.
- Items marked *Proposed* in the design document, including everything in its
  Section 9, are not decisions until recorded here.

## 2026-11-28 — Bake-off working conventions

- The conventions of the closure-sprint reference codes are the working rules
  for `model-bakeoff/`, stated in `AGENTS.md` under "Bake-off conventions
  (Round 1)".
- Parameters live in the driver scripts; a run is specified by driver,
  arguments, and code revision. There are no separate configuration files.
- Drivers write pickles to `model-bakeoff/data/` and figures to
  `model-bakeoff/figs/`; both are generated, git-ignored, and replaced on
  re-running with the same arguments.
- Gates are scripts that print measured against exact values; they are
  compared by hand with the reference table in the design document.
- Scores are printed by `make_figs.py` from the saved pickles.
- This replaces, for the bake-off, the earlier rules requiring a committed
  configuration file per experiment, a standard metrics schema, and no
  overwriting of result directories. `hani-to-algorithms/` keeps those rules.
- The `configs/`, `results/`, `scripts/`, `tests/`, and `src/` folders of
  `model-bakeoff/` are scaffold from the earlier design and are not used by
  Round 1.

## Open decisions

Round 1:

- The four open items in Section 9 of `heat_flux_closure_benchmark.md` (harness
  oracle test, linear-kernel baseline, a posteriori scoring in time, a priori
  protocol for closures with memory). A velocity-boundary tolerance was
  considered and dropped on 2026-11-28.
- Hidden-set parameters, sprint dates, owners, and participants.
- Whether non-closure methods are run as unranked black-box controls.
- Whether the reference codes move into the package and results schema.

Long-range program (not active):


- Canonical solver choices for hard-sphere/Boltzmann and NLS/wave-kinetic
  tracks.
- Dusty-plasma scientific owner, reference particle/wake/field physics,
  independent validation quantities, and first small parameter sweep.
- Version-0 supernova 3D reference ensemble, angle/volume projection, reduced
  1D carrier, turbulent closure target, and rollout observables.
- Projected cumulant basis, estimator, maximum order, and uncertainty method.
- Interaction-history representation and time-layer definition.
- Nondimensionalization and parameter ranges.
- Fidelity hierarchy and reference solver.
- In-distribution and out-of-distribution splits.
- Compute and data budgets.
- Exact version-0 model-interface and metric schemas within the approved common
  harness architecture.
- Project license.
