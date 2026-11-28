# TEMPEST heat-flux closure sprint: participant codes

One model is shared by everyone: the 1D1V Vlasov–Lenard–Bernstein (Dougherty) equation
for electrons on an immobile uniform ion background, periodic in x, in units of
omega_p, lambda_D and v_t0:

    df/dt + v df/dx - E df/dv = nu d/dv[(v-u) f + T df/dv] + H(x,t) d2f/dv2,   dE/dx = 1 - n

Its density, momentum and energy moments are exact. The only unknown in the fluid
equations is the heat flux q, and your closure supplies it.

| File | What it is |
|---|---|
| `vlb.py` | Ground truth: solves the kinetic equation. |
| `moments3.py` | The exact n, u, p moment equations plus the closure plug-in (`Closure` base class). |
| `closures.py` | Baselines: Fourier, flux-limited, linear kernel, Grad 4-moment (a stateful example). |
| `linear_theory.py` | Exact linear theory, used by the linear tier. |
| `hotspot.py` | Generates the truth and the baseline runs for the heated hot spot. |
| `evaluate.py` | Scores one closure class. |
| `harness.py` | Shared machinery for `evaluate.py`. |
| `example_entry.py` | Smallest possible entry (Fourier's law), as a template. |

Verification scripts for the solvers. You do not need them to score an entry:

| File | What it is |
|---|---|
| `test_gates.py` | Kinetic solver: Landau damping against exact values, and conservation of number, momentum and energy. About 10 seconds. |
| `gate_linear.py` | Kinetic solver against exact linear theory at k*lambda = 0.03 to 3. About 3 minutes. |
| `conv.py` | Kinetic solver: convergence in time step and velocity grid. |
| `fluid_linear.py` | Baseline closures on the linear problems. |
| `make_figs.py` | Figures and the baseline score table; needs the outputs of `gate_linear.py`, `fluid_linear.py` and both `hotspot.py` runs. |

Requirements: Python 3, NumPy, SciPy; Matplotlib for `make_figs.py` only. No compiled
extensions.

## Setup

Keep the folder layout as unpacked: the scripts write to `../data/` and `../figs/`.

    sprint/
      code/    <- run everything from here
      data/    <- starts empty
      figs/    <- starts empty

Optionally, check the kinetic solver first. It prints measured values next to exact ones:

    python test_gates.py

Generate the truth once (about a minute each on one core):

    python hotspot.py poisson
    python hotspot.py none

Check the setup with the template entry. It is Fourier's law, so its scores should match
the Fourier baseline row:

    python evaluate.py example_entry.py:MyClosure

## Writing a closure

```python
from moments3 import Closure

class MyClosure(Closure):
    name = "my-closure"
    def heat_flux(self, grid, s, aux):
        # s.n, s.u, s.T, s.p, s.E, s.t ; s.nu, s.lam = sqrt(T)/nu, s.kappaF = nT/(2 nu)
        return -s.kappaF * grid.ddx(s.T)
```

The one rule: q may depend only on the fluid state (n, u, T, E), the time t, and fields
your closure carries itself. It never sees f.

Closures with memory or extra moments set `n_aux` and implement `init_aux` and
`aux_rhs`; see `Grad4` in `closures.py`. Set `dt_limit` if your model is stiff. Your
class is created with no arguments, so give any settings default values.

## Scoring

    python evaluate.py path/to/your_file.py:YourClass

| Score | Definition |
|---|---|
| A priori | Relative L2 error in q on truth snapshots, averaged over t = 10, 25, 50, 100. "n/a" for closures with their own evolving fields. |
| Linear tier | Largest deviation of T_hat(t) from exact theory, divided by the perturbation size, at k*lambda = 0.03, 0.1, 0.3, 1, 3. |
| A posteriori | ||T - T_true|| / ||T_true - <T_true>|| at t = 100, with the electric field (Poisson) and without (field-free). |
| Gate | Every problem must run to the end; a failure is reported with the time it occurred. |
| Cost | Wall time of the hot-spot run relative to Fourier's. |

The scores are reported separately and are not combined. Results print to the screen and
are saved as `../data/eval_<YourClass>.pkl`.
