# TEMPEST heat-flux closure sprint: reference codes

Two codes share one model, the 1D1V Vlasov–Lenard–Bernstein (Dougherty) equation for
electrons on an immobile uniform ion background, periodic in x, in units of
omega_p, lambda_D and v_t0:

    df/dt + v df/dx - E df/dv = nu d/dv[(v-u) f + T df/dv] + H(x,t) d2f/dv2,   dE/dx = 1 - n

| File | What it is |
|---|---|
| `vlb.py` | Ground truth: solves the kinetic equation (spectral x and v shifts, TR-BDF2 conservative collisions, Strang splitting). |
| `moments3.py` | The exact n, u, p moment equations of the same model plus a closure plug-in (`Closure` base class), finite volume + SSP-RK3. Also `a_priori()` for Tier 0. |
| `closures.py` | Baselines: Fourier, flux-limited, linear kernel (LMV-type), Grad 4-moment (stateful example). |
| `linear_theory.py` | Exact linear theory: Hermite-chain time evolution and the static kappa(k) continued fraction. |
| `test_gates.py` | Landau damping and conservation gates. |
| `gate_linear.py`, `conv.py` | VLB against exact linear theory; time-step convergence. |
| `fluid_linear.py` | Baseline closures on the linear (Tier 1) problems. |
| `hotspot.py` | Tier 2 heated hot spot: truth plus all baselines, a priori and a posteriori. `python hotspot.py poisson` or `python hotspot.py none`; add `Nx Nv dt` for a truth-only convergence run. |
| `make_figs.py` | All figures in the deck. |

Added on 2026-11-28 (the files above are unchanged):

| File | What it is |
|---|---|
| `evaluate.py` | Scores one closure class under the sprint rules as delivered. `python evaluate.py path/to/entry.py:ClassName` |
| `evaluate_plus.py` | Scores one closure under the extended rules: solver floor, a posteriori at every output time, driven a priori for closures with memory, and a local-λ kernel baseline. Same usage. |
| `harness.py` | Shared machinery for the two evaluators (entry loading, failure-safe fluid runs, scores, the linear tier). |
| `oracle.py` | Runs the fluid solver with the true `q(x,t)` to measure the solver's own error; also saves the truth history used by `evaluate_plus.py`. `python oracle.py poisson`, `python oracle.py none`. |
| `closures_extra.py` | Extra baselines for `evaluate_plus.py`: the delivered kernel under the name "fixed lambda", and a kernel with locally varying mean free path. |
| `example_entry.py` | Smallest possible entry (Fourier's law), as a template. |

Closure development, added on 2026-11-28:

| File | What it is |
|---|---|
| `my_closures.py` | `ChainClosure`: the exact q equation closed with the static Hermite-chain response. The starting point; its non-uniform source is incomplete (see `entries/m4_referee.py`, `entries/m2_localize.py`). |
| `cases.py` | Training, validation, held-out and public hot-spot cases; truth generator and a scorer for any case. |
| `entries/` | Closures built on top of `ChainClosure` by eight parallel studies, with their training scripts, weights and logs. `m*` are derived, `p*` are learned or tuned. |
| `entries/consolidated_2026-11-28/` | One independent re-scoring of the recommended closures on the held-out and public cases (JSON per closure, the list, and the script). |
| `make_closure_slides.py` | Figures, score tables and quoted numbers for the closure slides (`docs/closure_slides/closures.tex`). `python make_closure_slides.py run` reruns the closures on the public problems and the linear tier; `python make_closure_slides.py extra` scores the sprint baselines and any entries listed in `entries/colleagues.txt` on the public and held-out cases; without arguments it builds from saved output. |
| `lift_f.py` | Lifts a closure's fluid run back to a distribution `f` by solving the kinetic equation with the closure's `n, u, T` (and the field of its `n`) prescribed, which makes it linear. Nothing is fitted. `python lift_f.py run [tags] [--closures Name ... | all] [--nproc N] [--fresh]` reruns the truth for each case, lifts the true history (the gate) and each closure's history, and writes `../data/lift_f_<tag>.pkl`; it adds the named closures (`all` for every one) to a case's saved file. Without `run` it prints the table (true error, truth-free defect, distance of `f` from the true `f`) and writes `../figs/lift_f_<tag>.png`, `lift_f_summary.png/.pdf`, and for the slides `lift_f_profiles.pdf`, `lift_f_table.tex` and `lift_f_numbers.tex`. Uses a subclass of `vlb.VLB`; `vlb.py` is unchanged. |
| `time_closures.py` | Wall time of every closure's fluid run, one run at a time in one process, with the steps counted, and of the kinetic code on the same cases. The wall times saved with the scores come from runs made several at a time and are not used. `python time_closures.py run [tags] [--closures Name ...] [--fresh]` writes `../data/time_closures.pkl` and can be resumed; without `run` it prints the table and writes `../figs/closure_timing.tex`, `closure_timing_numbers.tex`, `closure_timing.pdf` and `closure_cost_error.pdf`. The run loop is `harness.run_fluid` with a step counter; `harness.py` is unchanged. |
| `make_f_movie.py` | Movie of the kinetic `f(v)` at three positions on a public hot-spot problem, next to the `f` implied by each closure's `n, u, T, q`. `python make_f_movie.py run [field] [Name ...]` saves `f` every `t = 1` and runs the named closures (any name `lift_f.py` knows); without `run` it builds `../figs/f_movie_<field>.gif` from the saved output. |

Both evaluators need `python hotspot.py poisson` and `python hotspot.py none` first;
`evaluate_plus.py` also needs the two `oracle.py` runs.

Requirements: Python 3, NumPy, SciPy, Matplotlib. No compiled extensions.

Run time on one core: the hot spot truth (256 x 256, t = 100) takes about 2 minutes. All
the closure runs together take about a minute. The linear gate takes about 3 minutes.

## Writing a closure

```python
from moments3 import Closure, Grid, Moments3

class MyClosure(Closure):
    name = "my-closure"
    def heat_flux(self, grid, s, aux):
        # s.n, s.u, s.T, s.p, s.E, s.t ; s.nu, s.lam = sqrt(T)/nu, s.kappaF = nT/(2 nu)
        return -s.kappaF * grid.ddx(s.T)

g = Grid(L=400.0, Nx=256, nu0=0.005, nu_model="coulomb", field="poisson")
m = Moments3(g, MyClosure(), heating=...)   # same H(x,t) as the truth
m.set_state(n=1.0, u=0.0, T=...)
snaps = m.run(100.0, [10, 25, 50, 100])
```

Closures with memory or extra moments set `n_aux` and implement `init_aux` and
`aux_rhs`; see `Grad4` in `closures.py`. Set `dt_limit` if your model is stiff.
