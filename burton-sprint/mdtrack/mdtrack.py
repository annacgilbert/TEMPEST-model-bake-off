#!/usr/bin/env python3
"""
mdtrack.py -- a small 3D molecular-dynamics code that produces synthetic
particle trajectories for testing particle-tracking and force-inference
pipelines.

The manual (docs/manual.pdf) is the main reference. This header is a code map.

CODE MAP (read top to bottom; each block is short)
--------------------------------------------------
  1. Params            all user parameters, their defaults and their meaning
  2. Pair potentials   POTENTIALS registry; LJ and Yukawa; add your own here
  3. pair_forces       all-pairs O(N^2) force and energy evaluation
  4. wall_forces       optional cylindrical tube confinement (along x)
  5. flow_velocity     background flow u(r, t) that the Langevin bath relaxes to
  6. Initial state     random blob with rejection + Maxwell-Boltzmann velocities
  7. run               the time loop (velocity Verlet / BAOAB) and data output
  8. Input handling    TOML input file + command-line overrides

EQUATION OF MOTION
------------------
  m dv/dt = F_pair + F_wall - m*gamma*(v - u(r,t)) + sqrt(2*m*gamma*kT) * xi(t)

  with xi(t) Gaussian white noise. Setting gamma = 0 removes the last two terms
  and the code is plain velocity Verlet (NVE). Units are reduced: by default
  sigma = epsilon = m = k_B = 1, so time is in units of sigma*sqrt(m/epsilon).

USAGE
-----
  python mdtrack.py                                  # built-in defaults
  python mdtrack.py --config examples/tube_poiseuille.toml          # input file
  python mdtrack.py --config examples/tube_poiseuille.toml --T 0.6 --out cooler
  python mdtrack.py --help                           # list every parameter

  Precedence: built-in defaults  <  input file  <  command-line flags.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import time
import tomllib
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np


# =============================================================================
# 1. PARAMETERS
# -----------------------------------------------------------------------------
# Every field below can be set in a TOML input file (any [section] name may be
# used for grouping; sections are only for readability) or on the command line
# as --name value. The comment after each field is its documentation.
# =============================================================================
@dataclass
class Params:
    # --- system --------------------------------------------------------------
    N: int = 200                  # number of particles
    m: float = 1.0                # particle mass (all particles identical)

    # --- pair potential --------------------------------------------------------
    potential: str = "lj"         # key into POTENTIALS: "lj" or "yukawa"
    eps: float = 1.0              # LJ well depth epsilon
    sigma: float = 1.0            # LJ length sigma
    A_yuk: float = 1.0            # Yukawa strength:  u(r) = A_yuk * exp(-r/lambda_D) / r
    lambda_D: float = 1.0         # Yukawa screening length
    rc: float = 2.5               # interaction cutoff distance (absolute units)

    # --- initial blob ----------------------------------------------------------
    rho_init: float = 0.3         # number density of the initial sphere; sets its radius
    r_min: float = 0.9            # minimum allowed initial pair separation (rejection)

    # --- Langevin bath and background flow ----------------------------------------
    T: float = 0.8                # bath temperature, k_B*T, measured in the flow frame
    gamma: float = 0.5            # friction rate (1/time). 0 => pure velocity Verlet
    flow: str = "uniform"         # "uniform" or "poiseuille" (poiseuille needs tube = true)
    drift: list = field(default_factory=lambda: [0.5, 0.0, 0.0])
                                  # uniform: flow velocity vector.
                                  # poiseuille: drift[0] is the centreline speed along x.

    # --- confinement -----------------------------------------------------------
    tube: bool = False            # cylindrical tube with its axis along x through y = z = 0
    R_tube: float = 8.0           # tube radius
    k_wall: float = 20.0          # harmonic wall stiffness, active only for r_perp > R_tube

    # --- time stepping -----------------------------------------------------------
    dt: float = 0.005             # time step
    n_steps: int = 20000          # number of time steps
    n_dump: int = 50              # write a snapshot every n_dump steps
    seed: int = 1                 # random seed (initial state and noise); same seed => same run

    # --- output ------------------------------------------------------------------
    out: str = "traj"             # output file stem: writes <out>.npz and <out>.params.json
    save_velocities: bool = True  # store v in the output
    save_forces: bool = True      # store f_pair, f_wall and u_flow in the output
    verbose: bool = True          # print progress

    def validate(self):
        """Catch inconsistent settings early, with a readable message."""
        errs = []
        if self.N < 1: errs.append("N must be >= 1")
        if self.dt <= 0: errs.append("dt must be > 0")
        if self.n_dump < 1: errs.append("n_dump must be >= 1")
        if self.gamma < 0: errs.append("gamma must be >= 0")
        if self.T < 0: errs.append("T must be >= 0")
        if self.potential not in POTENTIALS:
            errs.append(f"potential must be one of {sorted(POTENTIALS)}")
        if self.flow not in ("uniform", "poiseuille"):
            errs.append("flow must be 'uniform' or 'poiseuille'")
        if self.flow == "poiseuille" and not self.tube:
            errs.append("flow = 'poiseuille' needs tube = true (profile is defined by R_tube)")
        if len(self.drift) != 3: errs.append("drift must have 3 components")
        if errs:
            sys.exit("Parameter error:\n  " + "\n  ".join(errs))


# =============================================================================
# 2. PAIR POTENTIALS
# -----------------------------------------------------------------------------
# A potential "factory" takes Params and returns a function pair(r2) that maps
# an array of squared distances r2 (all < rc^2) to two arrays:
#     u(r)        pair energy
#     f(r)/r      radial force divided by r, i.e. -(1/r) du/dr
# Returning f/r (not f) lets the caller form the force vector as d * (f/r)
# without a square root. Both potentials are shifted so u(rc) = 0; the force
# is simply truncated at rc.
#
# TO ADD A POTENTIAL: write a factory like the two below and register it in
# POTENTIALS. Nothing else in the code needs to change.
# =============================================================================
def make_lj(p: Params):
    """Lennard-Jones: u = 4 eps [ (sigma/r)^12 - (sigma/r)^6 ]."""
    eps, s2 = p.eps, p.sigma**2
    sr6c = (s2 / p.rc**2) ** 3
    u_shift = 4.0 * eps * (sr6c * sr6c - sr6c)       # makes u(rc) = 0

    def pair(r2):
        sr6 = (s2 / r2) ** 3
        u = 4.0 * eps * (sr6 * sr6 - sr6) - u_shift
        f_over_r = 24.0 * eps * (2.0 * sr6 * sr6 - sr6) / r2
        return u, f_over_r

    return pair


def make_yukawa(p: Params):
    """Screened Coulomb (Yukawa): u = A exp(-r/lambda_D) / r. Purely repulsive,
    so an unconfined blob will expand; see the manual on confinement."""
    A, lam = p.A_yuk, p.lambda_D
    u_shift = A * np.exp(-p.rc / lam) / p.rc

    def pair(r2):
        r = np.sqrt(r2)
        e = A * np.exp(-r / lam) / r
        u = e - u_shift
        f_over_r = e * (1.0 / r + 1.0 / lam) / r      # -(du/dr)/r
        return u, f_over_r

    return pair


POTENTIALS = {"lj": make_lj, "yukawa": make_yukawa}


# =============================================================================
# 3. PAIR FORCES
# -----------------------------------------------------------------------------
# Straightforward all-pairs evaluation, vectorized with NumPy. Cost per step is
# O(N^2) in time and memory; it is comfortable up to N ~ 2000. For larger N,
# replace this function with a cell-list or neighbour-list version (same
# signature) -- see the manual.
# =============================================================================
@lru_cache(maxsize=4)
def _pair_indices(N):
    """Index arrays (i, j) for all pairs i < j; cached because N is fixed."""
    return np.triu_indices(N, k=1)


def pair_forces(x, pair, rc2):
    """Return (forces of shape (N, 3), total pair energy)."""
    i, j = _pair_indices(x.shape[0])
    d = x[i] - x[j]                                    # separation vectors r_i - r_j
    r2 = np.einsum("ij,ij->i", d, d)
    keep = r2 < rc2                                    # apply the cutoff
    i, j, d, r2 = i[keep], j[keep], d[keep], r2[keep]
    u, f_over_r = pair(r2)
    fij = d * f_over_r[:, None]                        # force on i due to j
    f = np.zeros_like(x)
    np.add.at(f, i, fij)                               # Newton's third law:
    np.add.at(f, j, -fij)                              # j feels the opposite force
    return f, u.sum()


# =============================================================================
# 4. CONFINEMENT
# -----------------------------------------------------------------------------
# Soft cylindrical wall: a particle whose distance from the x axis exceeds
# R_tube feels a harmonic restoring force -k_wall (r_perp - R_tube) toward the
# axis. Nothing acts along x, so particles stream freely down the tube.
# To add a different trap (e.g. a harmonic well), edit this function.
# =============================================================================
def wall_forces(x, p: Params):
    f = np.zeros_like(x)
    if not p.tube:
        return f
    yz = x[:, 1:3]
    rp = np.sqrt(np.einsum("ij,ij->i", yz, yz))        # distance from the tube axis
    out = rp > p.R_tube
    if np.any(out):
        mag = -p.k_wall * (rp[out] - p.R_tube) / rp[out]
        f[out, 1:3] = yz[out] * mag[:, None]
    return f


# =============================================================================
# 5. BACKGROUND FLOW
# -----------------------------------------------------------------------------
# u(r, t) is the velocity of the background fluid (e.g. the neutral gas in a
# dusty plasma). The Langevin bath relaxes each particle's velocity toward the
# local u, so particles are advected by the flow and thermalized in its frame.
# To add a flow (shear, vortex, time-dependent, interpolated from data), add a
# branch here and allow its name in Params.validate().
# =============================================================================
def flow_velocity(x, t, p: Params):
    u = np.zeros_like(x)
    if p.flow == "uniform":
        u[:] = np.asarray(p.drift, dtype=float)
    elif p.flow == "poiseuille":
        # parabolic profile, maximum drift[0] on the axis, zero at the wall
        rp2 = x[:, 1] ** 2 + x[:, 2] ** 2
        u[:, 0] = p.drift[0] * np.clip(1.0 - rp2 / p.R_tube**2, 0.0, None)
    return u


# =============================================================================
# 6. INITIAL STATE
# -----------------------------------------------------------------------------
# Positions: uniform random points inside a sphere of radius
#     R_blob = (3 N / (4 pi rho_init))^(1/3)
# centred at the origin, accepted only if no closer than r_min to any
# previously accepted point (random sequential addition). With a tube, points
# are also required to lie inside the tube. Velocities: Maxwell-Boltzmann at T
# with the centre-of-mass velocity removed, plus the local flow velocity.
# =============================================================================
def random_blob(p: Params, rng, max_tries: int = 5_000_000):
    R_blob = (3.0 * p.N / (4.0 * np.pi * p.rho_init)) ** (1.0 / 3.0)
    x = np.empty((p.N, 3))
    n, tries, rmin2 = 0, 0, p.r_min**2
    while n < p.N:
        tries += 1
        if tries > max_tries:
            sys.exit(f"Placed only {n}/{p.N} particles. Lower rho_init or r_min "
                     "(random sequential addition jams near packing fraction ~0.38).")
        c = rng.uniform(-R_blob, R_blob, 3)
        if c @ c > R_blob**2:
            continue                                   # outside the sphere
        if p.tube and c[1] ** 2 + c[2] ** 2 > p.R_tube**2:
            continue                                   # outside the tube
        if n and np.min(np.sum((x[:n] - c) ** 2, axis=1)) < rmin2:
            continue                                   # too close to a neighbour
        x[n] = c
        n += 1
    return x, R_blob


def initial_velocities(x, p: Params, rng):
    v = rng.normal(0.0, np.sqrt(p.T / p.m), size=x.shape)
    v -= v.mean(axis=0)                                # zero net momentum in the flow frame
    return v + flow_velocity(x, 0.0, p)


# =============================================================================
# 7. TIME LOOP
# -----------------------------------------------------------------------------
# One step of BAOAB (Leimkuhler & Matthews 2013):
#     B: v += (dt/2) F/m           half kick
#     A: x += (dt/2) v             half drift
#     O: v  = u + c1 (v - u) + c2 xi   exact Ornstein-Uhlenbeck update about the
#                                      local flow u, c1 = exp(-gamma dt),
#                                      c2 = sqrt((1 - c1^2) T / m)
#     A: x += (dt/2) v             half drift
#        F = F(x)                  one force evaluation per step
#     B: v += (dt/2) F/m           half kick
# With gamma = 0 the O step is skipped and B-A-A-B is exactly velocity Verlet.
# =============================================================================
def run(p: Params):
    p.validate()
    rng = np.random.default_rng(p.seed)
    pair = POTENTIALS[p.potential](p)
    rc2 = p.rc**2

    # ---- initial state and forces ----
    x, R_blob = random_blob(p, rng)
    v = initial_velocities(x, p, rng)
    fp, U = pair_forces(x, pair, rc2)
    fw = wall_forces(x, p)
    f = fp + fw

    # ---- output buffers: snapshot k is time k * n_dump * dt ----
    n_snap = p.n_steps // p.n_dump + 1
    buf = {"t": np.empty(n_snap), "x": np.empty((n_snap, p.N, 3)),
           "T_kin": np.empty(n_snap), "U_pot": np.empty(n_snap)}
    if p.save_velocities:
        buf["v"] = np.empty((n_snap, p.N, 3))
    if p.save_forces:
        for key in ("f_pair", "f_wall", "u_flow"):
            buf[key] = np.empty((n_snap, p.N, 3))

    def dump(k, t):
        uf = flow_velocity(x, t, p)
        w = v - uf                                     # peculiar velocity (flow frame)
        buf["t"][k] = t
        buf["x"][k] = x
        buf["T_kin"][k] = p.m * np.einsum("ij,ij->", w, w) / (3.0 * p.N)
        buf["U_pot"][k] = U
        if p.save_velocities:
            buf["v"][k] = v
        if p.save_forces:
            buf["f_pair"][k], buf["f_wall"][k], buf["u_flow"][k] = fp, fw, uf

    # ---- integrator constants ----
    dt, hdt, im = p.dt, 0.5 * p.dt, 1.0 / p.m
    langevin = p.gamma > 0.0
    if langevin:
        c1 = np.exp(-p.gamma * dt)
        c2 = np.sqrt((1.0 - c1 * c1) * p.T / p.m)

    if p.verbose:
        print(f"mdtrack: N={p.N} potential={p.potential} R_blob={R_blob:.2f} "
              f"T={p.T} gamma={p.gamma} flow={p.flow} drift={p.drift} "
              f"tube={p.tube} steps={p.n_steps} dt={dt} snapshots={n_snap}")

    # ---- main loop ----
    k = 0
    dump(k, 0.0)
    t0 = time.time()
    for step in range(1, p.n_steps + 1):
        t = (step - 1) * dt                            # time at the start of this step
        v += hdt * im * f                              # B
        x += hdt * v                                   # A
        if langevin:                                   # O
            uf = flow_velocity(x, t + hdt, p)
            v = uf + c1 * (v - uf) + c2 * rng.standard_normal(x.shape)
        x += hdt * v                                   # A
        fp, U = pair_forces(x, pair, rc2)              # new forces at t + dt
        fw = wall_forces(x, p)
        f = fp + fw
        v += hdt * im * f                              # B

        if step % p.n_dump == 0:
            k += 1
            dump(k, step * dt)
            if p.verbose and k % max(1, n_snap // 10) == 0:
                print(f"  t={step*dt:9.2f}  T_kin={buf['T_kin'][k]:.3f}  "
                      f"U/N={U/p.N:+.3f}  ({time.time()-t0:.1f} s)")

    # ---- write output ----
    pdict = dataclasses.asdict(p)
    buf["ids"] = np.arange(p.N)
    buf["params"] = json.dumps(pdict)
    np.savez_compressed(p.out + ".npz", **buf)
    with open(p.out + ".params.json", "w") as fh:
        json.dump(pdict, fh, indent=2)
    if p.verbose:
        print(f"wrote {p.out}.npz and {p.out}.params.json ({time.time()-t0:.1f} s)")
    return buf


# =============================================================================
# 8. INPUT HANDLING
# -----------------------------------------------------------------------------
# load_config flattens one level of TOML tables, so
#     [thermostat]
#     T = 0.8
# and a top-level  T = 0.8  mean the same thing. Unknown keys are an error
# (this catches typos). Command-line flags are applied last.
# =============================================================================
FIELDS = {f.name: f for f in dataclasses.fields(Params)}


def load_config(path):
    try:
        with open(path, "rb") as fh:
            raw = tomllib.load(fh)
    except FileNotFoundError:
        sys.exit(f"Input file not found: {path}")
    except tomllib.TOMLDecodeError as e:
        sys.exit(f"Could not parse {path}: {e}")
    flat = {}
    for key, val in raw.items():
        if isinstance(val, dict):                      # a [section]
            flat.update(val)
        else:
            flat[key] = val
    unknown = sorted(set(flat) - set(FIELDS))
    if unknown:
        sys.exit(f"Unknown parameter(s) in {path}: {unknown}\n"
                 f"Valid names: {sorted(FIELDS)}")
    return flat


def parse_args(argv=None) -> Params:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", help="TOML input file")
    defaults = Params()
    for name in FIELDS:
        val = getattr(defaults, name)
        # default=SUPPRESS: only flags actually given override the input file
        if isinstance(val, bool):
            ap.add_argument(f"--{name}", action=argparse.BooleanOptionalAction,
                            default=argparse.SUPPRESS, help=f"(default {val})")
        elif isinstance(val, list):
            ap.add_argument(f"--{name}", type=float, nargs=3,
                            default=argparse.SUPPRESS, help=f"(default {val})")
        else:
            ap.add_argument(f"--{name}", type=type(val),
                            default=argparse.SUPPRESS, help=f"(default {val})")
    args = vars(ap.parse_args(argv))
    settings = load_config(args.pop("config")) if args.get("config") else {}
    args.pop("config", None)
    settings.update(args)
    return Params(**settings)


if __name__ == "__main__":
    run(parse_args())
