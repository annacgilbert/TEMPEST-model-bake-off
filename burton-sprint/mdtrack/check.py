#!/usr/bin/env python3
"""
check.py -- quick validation of mdtrack.py. Run after any change to the code:

    python check.py

Each test prints PASS or FAIL with the number it checked. Takes about a minute.

  1. Forces equal -grad U (finite differences) for every registered potential
  2. Pair forces sum to zero (Newton's third law)
  3. gamma = 0: total energy is conserved, and the error scales as dt^2
  4. gamma = 0: centre-of-mass velocity (the drift) is conserved exactly
  5. Langevin: kinetic temperature in the flow frame matches T
  6. Langevin: the drift is maintained; COM velocity fluctuates by sqrt(T/(m N))
  7. Same seed gives bit-identical trajectories
"""
import dataclasses
import os
import tempfile

import numpy as np

import mdtrack as md

results = []
tmp = tempfile.mkdtemp()


def report(name, ok, detail):
    results.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def quiet(**kw):
    """Params for a test run: silent, writing into a temp directory."""
    kw.setdefault("out", os.path.join(tmp, "t"))
    return md.Params(verbose=False, **kw)


# 1 & 2: forces vs finite-difference gradient, and momentum conservation
rng = np.random.default_rng(0)
for name in md.POTENTIALS:
    p = quiet(N=30, potential=name, rho_init=0.2)
    x, _ = md.random_blob(p, rng)
    pair = md.POTENTIALS[name](p)
    f, _ = md.pair_forces(x, pair, p.rc**2)
    h, err = 1e-6, 0.0
    for i in range(5):
        for a in range(3):
            xp, xm = x.copy(), x.copy()
            xp[i, a] += h; xm[i, a] -= h
            dU = (md.pair_forces(xp, pair, p.rc**2)[1] - md.pair_forces(xm, pair, p.rc**2)[1]) / (2 * h)
            err = max(err, abs(f[i, a] + dU) / (abs(f[i, a]) + 1e-3))
    report(f"force = -grad U ({name})", err < 1e-5, f"max rel. error {err:.1e}")
    net = np.abs(f.sum(axis=0)).max()
    report(f"sum of pair forces ({name})", net < 1e-10, f"|sum F| = {net:.1e}")

# 3 & 4: energy conservation and drift conservation with gamma = 0
errs = []
for dt in (0.004, 0.002):
    p = quiet(gamma=0.0, dt=dt, n_steps=int(10 / dt), n_dump=int(0.5 / dt), T=0.8)
    d = md.run(p)
    E = 0.5 * p.m * np.einsum("kij,kij->k", d["v"], d["v"]) + d["U_pot"]
    errs.append(np.abs(E - E[0]).max() / p.N)
    if dt == 0.004:
        dv = np.abs(d["v"][-1].mean(0) - np.array(p.drift)).max()
        report("NVE drift conserved", dv < 1e-10, f"|<v>(t=10) - drift| = {dv:.1e}")
ratio = errs[0] / errs[1]
report("NVE energy conservation", errs[0] < 5e-3, f"max |dE|/N = {errs[0]:.1e} at dt=0.004")
report("NVE error ~ dt^2", 2.5 < ratio < 6.0, f"error ratio for dt halved = {ratio:.2f} (expect ~4)")

# 5 & 6: Langevin temperature and drift (use the tube so the blob stays together)
p = quiet(T=0.7, gamma=1.0, n_steps=12000, n_dump=20, tube=True, R_tube=5.0,
          drift=[0.5, 0.2, 0.0])
d = md.run(p)
burn = len(d["t"]) // 5
Tm = d["T_kin"][burn:].mean()
report("Langevin temperature", abs(Tm / p.T - 1) < 0.03, f"<T_kin> = {Tm:.3f} (target {p.T})")
# y-drift is opposed by the tube wall, so test x only
com = d["v"][burn:].mean(1)
mx, sx = com[:, 0].mean(), com[:, 0].std()
s_exp = np.sqrt(p.T / (p.m * p.N))
report("Langevin drift maintained (x)", abs(mx - p.drift[0]) < 4 * s_exp,
       f"<v_x> = {mx:.3f} (drift {p.drift[0]})")
report("COM velocity fluctuation", abs(sx / s_exp - 1) < 0.3,
       f"std = {sx:.3f} (expect sqrt(T/mN) = {s_exp:.3f})")

# 7: reproducibility
p = quiet(n_steps=500, n_dump=100)
a = md.run(p)["x"]; b = md.run(dataclasses.replace(p))["x"]
report("same seed -> same run", np.array_equal(a, b), "trajectories identical" if np.array_equal(a, b) else "differ")

print(f"\n{sum(results)}/{len(results)} checks passed")
raise SystemExit(0 if all(results) else 1)
