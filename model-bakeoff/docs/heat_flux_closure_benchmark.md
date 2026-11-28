# Heat-Flux Closure Benchmark (Round 1)

Status: **Active design.** Adopted on 2026-11-28 as the working design of the
bake-off (see `DECISIONS.md`). Sections marked *Proposed* are not yet binding.

This document describes the bake-off as it is actually implemented by the
reference codes in [`../code/`](../code/) and presented in
`../../shared/references/The_Heat_Flux_Closure_Sprint.pdf` (M. Murillo,
November 2026). It replaces the earlier multi-track design as the plan of
record for near-term work. The earlier documents are kept as the long-range
program; Section 11 says how they relate.

## 1. The question

Laser-fusion design codes rely on electron heat-flux closures that are tuned
rather than tested, and published nonlocal models are each validated against a
different kinetic code on a different problem. Round 1 removes every difference
except the closure:

- everyone shares one kinetic equation, which is the ground truth;
- its first three moments are taken exactly, so the fluid model has a single
  unknown, the heat flux `q`;
- an entry supplies `q`, and nothing else.

Any difference between an entry's run and the truth is then closure error plus
numerical error, and Section 8 is about keeping those two apart.

## 2. Scale-transition ledger

| Object | Round 1 definition |
|---|---|
| High-fidelity state | Electron distribution `f(x, v, t)`, 1D1V, periodic in `x`, immobile uniform ions |
| High-fidelity equation | Vlasov–Lenard–Bernstein (Dougherty): `∂t f + v ∂x f − E ∂v f = ν ∂v[(v−u) f + T ∂v f] + H(x,t) ∂v² f`, `∂x E = 1 − n` |
| Retained state | `n`, `u`, `T` (equivalently `n`, `nu`, energy), and `E` from Poisson |
| Discarded information | All central moments of order 3 and above (Hermite modes `m ≥ 3`): tails, skewness, history |
| Reduced equations | The exact `n`, `nu`, energy moment equations; collisions vanish from them identically |
| Not a closure here | `p = nT` (a definition in 1V); stress (absent in 1V); ion terms (absent); `E` and `H` (shared by truth and model) |
| Closure | `q = ½ ∫ (v−u)³ f dv` |
| Classical operator | Fourier: `q = −κ_F ∂x T`, `κ_F = nT/(2ν)` |
| Exact closure defect | `q + κ_F ∂x T = −(1/3ν)[∂t q + ∂x(uq) + 3q ∂x u + ½ ∂x(r − r_M)]`, `r_M = 3p²/n` |
| Scaling coordinate | `kλ` for linear problems, `λ/L_T` for the hot spot, with `λ = √T/ν` |
| Collision frequency | `ν = ν0` (linear tier) or `ν = ν0 n T^(−3/2)` (hot spot), so `λ ∝ T²/n` |
| Units | `t` in `1/ω_p`, `x` in `λ_D`, `v` in `v_t0 = √(T0/m)`, `n` in `n0`, `T` in `T0` |
| Required limit | Recovery of Fourier as `kλ → 0` |

Known limitation, stated in the deck: the Lenard–Bernstein `ν` does not depend
on `v`, so nonlocality per unit `kλ` is milder than for Coulomb collisions.
Round 1 reaches strong nonlocality through `λ ∝ T²` and a 10:1 temperature
contrast instead.

## 3. Reference codes

All in [`../code/`](../code/); plain NumPy/SciPy/Matplotlib.

| File | Role |
|---|---|
| `vlb.py` | Ground truth. Strang splitting `C(Δt/2) X(Δt/2) V(Δt) X(Δt/2) C(Δt/2)`; spectral shifts in `x` and `v`; TR-BDF2 on a conservative central discretization of the collision flux |
| `moments3.py` | Fluid harness: finite volume, MUSCL with MC limiter, Rusanov flux (`γ = 3`), SSP-RK3; `q` enters as a centred face flux. Defines `Grid`, `Closure`, `Moments3`, `a_priori` |
| `closures.py` | Baselines: Fourier, flux-limited (`f = 0.1`), linear kernel, Grad 4-moment |
| `linear_theory.py` | Exact linear theory: Hermite-chain propagator and the static `κ(k)/κ_F` continued fraction |
| `test_gates.py` | Landau damping and conservation gates |
| `gate_linear.py`, `conv.py` | Truth against exact linear theory; time-step convergence |
| `fluid_linear.py` | Baselines on the linear tier |
| `hotspot.py` | Tier 2: truth plus all baselines, a priori and a posteriori |
| `make_figs.py` | Deck figures and the score table |

The codes are kept as delivered. The package scaffold in
`../src/tempest_bakeoff/` is still a placeholder and is not used by Round 1.

## 4. What an entry is

An entry is a subclass of `moments3.Closure`:

```python
class MyClosure(Closure):
    name = "my-closure"
    def heat_flux(self, grid, s, aux):
        # s.n, s.u, s.T, s.p, s.E, s.t, s.nu, s.lam, s.kappaF
        return -s.kappaF * grid.ddx(s.T)
```

Optional members: `n_aux`, `init_aux`, `aux_rhs` (memory or extra moments
carried as the entry's own fields), `setup`, and `dt_limit`.

The one rule: `q` may depend only on the fluid state `(n, u, T, E)`, the time
`t`, and the entry's own `aux` fields. It never sees `f`.

Analytic formulas, nonlocal kernels, moment or memory models, and learned
closures are all admissible, and all are ranked against one another because
they approximate the same object.

*Proposed.* Methods that do not produce a closure (a PINN for one solution, a
neural operator or world model that maps initial data to `T(x,t)`) are not
entries. They may be run as black-box controls, scored on `T(x,t)` only,
labelled as such, and left out of the ranking.

## 5. Test problems

| Tier | Problem | Scored on |
|---|---|---|
| 0, a priori | Truth snapshots of `(n, u, T, E)` from the problems below; predict `q(x)` | `‖q − q_true‖ / ‖q_true‖` |
| 1, linear | `T = 1 + 10⁻³ cos kx`, `k = 0.05`, constant `ν`, `kλ ∈ {0.03, 0.1, 0.3, 1, 3}` | `T̂(t)` history against exact theory |
| 2, heated hot spot | `L = 400`, `T0(x) = 0.1 + 0.9 S(x)`, `S = [½(1 + cos(2π(x − L/2)/L))]⁸`, `n = 1`, `ν0 = 0.005` Coulomb-scaled, `H = 0.005 S(x)`, run to `t = 100` | `T(x,t)` against truth; must run to the end |
| 2b, field-free | Tier 2 with `E = 0`: the hot spot drives flow and weak shocks | Same |

Reference resolutions in the code: truth `256 × 256`, `v_max = 6.5`,
`Δt = 0.05`, snapshots at `t = 0, 10, 25, 50, 100`; fluid harness on 256 cells
(64 for the linear tier).

Hidden test cases vary contrast, `ν0`, heating, and width. They decide the
ranking and are never available for tuning.

## 6. Scorecards

Reported separately and never averaged into one number:

1. **Completion gate.** The entry runs every problem to the end. A run that
   fails is reported as a failure with the time at which it failed.
2. **A priori.** Relative `L2` error in `q` on truth snapshots, averaged over
   `t = 10, 25, 50, 100`.
3. **A posteriori.** `‖T − T_true‖ / ‖T_true − ⟨T_true⟩‖` at `t = 100`.
4. **Cost** relative to Fourier.

The deck's baseline results (not re-run for this document):

| Baseline | Poisson a priori | Poisson a posteriori | Field-free a priori | Field-free a posteriori |
|---|---|---|---|---|
| Fourier | 2.22 | 0.23 | 1.41 | 0.19 |
| Flux-limited (`f = 0.1`) | 0.63 | 0.69 | 0.61 | 0.37 |
| Linear kernel | 1.84 | 0.22 | 1.18 | 0.18 |
| Grad (4-moment) | n/a | fails at `t ≈ 9` | n/a | fails |

The best closure a priori is the worst a posteriori. That disagreement is
itself a result, and it is why both tiers are scored.

## 7. Information budget

| Item | Round 1 |
|---|---|
| Equations available | The full kinetic equation and the exact moment system are public |
| Training data | Tier-0 truth snapshots of `(n, u, T, E, q, r)`; `f` on request |
| Public problems | Tiers 1, 2, 2b |
| Withheld | Hidden cases; they may not influence normalization, tuning, or training |
| Inference-time inputs | `(n, u, T, E)`, `t`, and the entry's `aux` |
| Solver calls at inference | None to the kinetic code |

Each entry declares what it used: equations, snapshots, `f`, trajectories,
history, and the number of truth runs it generated itself.

## 8. Separating numerical error from closure error

Three error sources must be reported separately.

**Truth discretization.** Gates reported in the deck for `vlb.py`:

| Gate | Reported result |
|---|---|
| Landau damping, `kλ_D = 0.5` | `γ = −0.1539` (exact `−0.1533`), `ω = 1.417` (exact `1.416`) |
| Linear relaxation against exact theory, `kλ ∈ [0.03, 3]` | `max |δT|/ε ≤ 1.6 × 10⁻³` |
| Time order (`Δt` halved) | `5.2 → 1.1 → 0.09 × 10⁻³` |
| Mass, momentum (500 steps) | `10⁻¹³`, `10⁻¹²` |
| Energy, with Poisson | `2 × 10⁻⁷` |
| Hot spot, `256² → 384²`, `Δt/2` | `δq/q = 3 × 10⁻⁴` |
| Positivity | `min f / max f ∼ −10⁻¹¹` |

**Harness discretization.** With Fourier at `kλ = 0.03` the harness reproduces
exact theory to 0.1% (`T̂ = 0.2240` against `0.2238` at `t = 1000`). A minmod
limiter on 32 cells gave `0.092`, because Rusanov dissipation exceeded the
physical diffusivity; this is why the MC limiter is used.

**Closure error.** Whatever remains.

The harness is verified only in the linear regime. Section 9, item 1, is the
missing check for the hot spot.

## 9. Open items before launch

*Proposed.* The sprint rules as delivered do not include any of these, and
`code/evaluate.py` scores entries without them. `code/evaluate_plus.py`
implements all four as an extended scoring, alongside the delivered one.
Whether any of them becomes a sprint rule is open.

First results from the extended harness (one run each, 2026-11-28, truth
`256 × 256`, `Δt = 0.05`, fluid 256 cells; saved in `data/oracle_*.pkl` and
`data/evalplus_MyClosure.pkl`):

- Item 1. With the true `q`, the fluid solver's a posteriori error at
  `t = 100` is 0.0008 (Poisson) and 0.0021 (field-free), against baseline
  scores of 0.18 to 0.69. It falls with resolution: 0.0030, 0.0008, 0.0003 on
  128, 256, 512 cells (Poisson) and 0.0090, 0.0021, 0.0008 (field-free). The
  baseline scores are not solver error.
- Item 2. A kernel with locally varying `λ` scores 0.35 a priori and 0.12 a
  posteriori at `t = 100` (Poisson), and 0.37 and 0.10 (field-free), against
  1.84 and 0.22, and 1.18 and 0.18, for the fixed-`λ` kernel. It costs about
  12 times Fourier. This is one implementation, not checked for convergence.
- Item 3. Per-time scores change the picture for the flux limiter: 0.05 at
  `t = 10` rising to 0.69 at `t = 100` (Poisson).
- Item 4. Under the driven protocol the Grad baseline scores 3.09 a priori
  (Poisson) and 2.43 (field-free); it still fails a posteriori near `t = 8`.

The four items:

1. **Oracle test of the harness on the hot spot.** Feed the true `q(x,t)` from
   the kinetic run to `Moments3` as a closure and measure the error in `T`. This
   is the floor below which a posteriori scores are numerical, and it should be
   published next to the scorecard, with a grid-refinement check.
2. **Linear-kernel baseline.** `LinearKernel` uses one mean free path, taken
   from the mean initial state, while `λ` varies by a factor of 100 across the
   hot spot. Either rename it ("fixed-λ linear kernel") or add a baseline with
   locally varying `λ`, so the scorecard is not read as a verdict on kernel
   closures in general.
3. **A posteriori scoring in time.** The score uses `t = 100` only, while the a
   priori score averages four times. Score `T` at all four output times and
   report both the average and the final value.
4. **A priori scoring of closures with memory.** A stateful entry has no
   defined Tier-0 answer from one snapshot (the Grad baseline starts from
   Fourier, hence "n/a"). Define a history protocol: drive `aux` with the truth
   sequence, then score `q`.

Dropped on 2026-11-28: a proposed acceptance threshold for the periodic
velocity boundary. `hotspot.py` continues to print the tail ratio at `±v_max`.

An earlier sixth item, that the codes' outputs, gates, and parameters did not
follow the repository rules, was resolved on 2026-11-28 by adopting the codes'
conventions as the rules. They are stated in `AGENTS.md` under "Bake-off
conventions (Round 1)": parameters live in the drivers, pickles go to
`model-bakeoff/data/` and figures to `model-bakeoff/figs/`, gates print
measured against exact values for comparison with the table in Section 8, and
scores are printed from the saved pickles.

## 10. How the round runs

From the deck. Five weeks:

1. launch, tutorial, public leaderboard;
2. development (weeks 2–3);
3. submissions frozen, hidden-set evaluation (week 4);
4. analysis and paper, open data and code (week 5).

Participants receive `moments3.py`, the closure interface, the four baselines,
the Tier-0 data, and the public problems. The benchmark is then introduced as
a community challenge.

Dates, owners, and the hidden-set parameters are open.

## 11. Later rounds, and the earlier design

Each later round adds one closure, in the deck's order:

| Round | Kinetic truth | New closure |
|---|---|---|
| 1 (this document) | 1D1V VLB, immobile ions | `q` |
| 2, anisotropy | 1D2V `(v∥, v⊥)` | `q` and `π = p∥ − p⊥` jointly |
| 3, ions | Kinetic or fluid ions, quasi-neutral | `q`, `π`, `Q_ei`; `u` fully live |
| 4, Coulomb tails | Speed-dependent `ν(v)`, conservation-corrected | Same, with realistic nonlocality |
| 5, non-ideal | Degenerate operator, SMP-based rates, correlation EOS | Nonlocal × non-ideal: the preheat foot |

Relation to the earlier documents in this folder:

| Earlier element | Status under this design |
|---|---|
| Stage 3, kinetic-to-moment closure (Track A3) | Round 1 is its concrete form |
| Common harness, one closure interface | Realized by `moments3.Closure` |
| A priori and a posteriori tests; separate scorecards; failures reported | Kept (Section 6) |
| Information budgets; no test leakage | Kept (Section 7) |
| Track A1 (hard particles to Boltzmann), A2 (NLS to wave kinetics) | Not part of the bake-off rounds; the cumulant work continues in `../../hani-to-algorithms/` |
| B1 dusty-plasma ladder, B2 supernova 3D-to-1D profile | Deferred; no activation planned before Round 1 is complete |
| PINN, neural operator, PINO, world-model families as ranked candidates | Not ranked; optional black-box controls (Section 4) |
| Projected cumulants and interaction histories as benchmark objects | Not used in Round 1; the retained/discarded split is the Hermite chain |
