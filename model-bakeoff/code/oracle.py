"""Oracle test of the 3-moment harness on the Tier-2 hot spot.

The kinetic truth is run with q(x) recorded at every step.  That true q(x,t) is then
handed to Moments3 as if it were a closure.  With an exact fluid solver the result
would reproduce the true T; what remains is the harness's own discretization error
under the exact flux.  It is reported with the same norm as the a posteriori score,
    ||T - T_true|| / ||T_true - <T_true>||,
at every output time and on several fluid grids.

The true q is prescribed and does not respond to errors in the fluid state, so this
measures the harness error under the exact flux; it is not a strict lower bound on
the score of a closure that feeds back on T.

usage: python oracle.py [field] [Nx Nv dt]      (same arguments as hotspot.py)
writes ../data/oracle_<field>_<Nx>_<Nv>_<dt>.pkl
"""
import numpy as np, pickle, time
from vlb import VLB
from moments3 import Grid, Moments3, Closure
from hotspot import P, L, T0, heat, times, field, Nx, Nv, dt

FLUID_NX = [Nx//2, Nx, 2*Nx]


def resample(q, n):
    """Periodic resampling of q from len(q) nodes to n nodes (same node origin)."""
    m = len(q)
    if n == m:
        return q
    if n < m:
        assert m % n == 0
        return q[::m//n]
    qh = np.fft.rfft(q)
    out = np.zeros(n//2 + 1, dtype=complex)
    out[:len(qh)] = qh
    out[m//2] *= 0.5 if m % 2 == 0 else 1.0     # split the Nyquist mode
    return np.fft.irfft(out, n)*n/m


class Oracle(Closure):
    name = "Oracle (true q)"
    def __init__(self, dt_store, Q):
        self.dt_store, self.Q = dt_store, Q          # Q[i] = q(x) at t = i*dt_store
    def heat_flux(self, g, s, aux):
        a = min(max(s.t/self.dt_store, 0.0), len(self.Q) - 1.0)
        i = min(int(a), len(self.Q) - 2); w = a - i
        return resample((1 - w)*self.Q[i] + w*self.Q[i+1], g.Nx)


def score(T, Ttrue):
    return np.linalg.norm(T - Ttrue)/np.linalg.norm(Ttrue - Ttrue.mean())


def main():
    s = VLB(L, Nx, Nv, P["vmax"], nu0=P["nu0"], nu_model="coulomb", field=field, heating=heat)
    s.set_maxwellian(1.0, 0.0, T0(s.x))
    t0 = time.time()
    m = s.moments(); H = {k: [m[k].copy()] for k in ("n", "u", "T", "q", "r")}; truth = {}
    nsteps = int(round(times[-1]/dt))
    for i in range(1, nsteps + 1):
        s.step(dt)
        m = s.moments()
        for k in H: H[k].append(m[k].copy())
        for tt in times[1:]:
            if abs(s.t - tt) < 1e-9:
                truth[tt] = {k: v.copy() for k, v in m.items()}
    H = {k: np.array(v) for k, v in H.items()}; Q = H["q"]
    print(f"VLB {field} Nx={Nx} Nv={Nv} dt={dt}: {time.time()-t0:.0f}s, max T(end)={truth[times[-1]]['T'].max():.3f}")
    out = dict(params=dict(P, field=field, Nx=Nx, Nv=Nv, dt=dt), x=s.x, truth=truth, fluid={}, scores={},
               hist=dict(dt=dt, **H))             # (n, u, T, q, r) at every truth step, for evaluate_plus.py
    for nf in FLUID_NX:
        g = Grid(L, nf, P["nu0"], "coulomb", field)
        m = Moments3(g, Oracle(dt, Q), heating=heat); m.set_state(1.0, 0.0, T0(g.x))
        t0 = time.time(); row = {}; status = "ok"
        try:
            snaps = m.run(times[-1], times[1:])[1:]
            for tt, sn in zip(times[1:], snaps):
                Tt = resample(truth[tt]["T"], nf) if nf <= Nx else truth[tt]["T"]
                Tf = sn["T"] if nf <= Nx else sn["T"][::nf//Nx]
                row[tt] = dict(score=float(score(Tf, Tt)), max_abs=float(np.max(abs(Tf - Tt))))
                if not np.all(np.isfinite(sn["T"])): status = f"non-finite at t={tt}"
            out["fluid"][nf] = snaps
        except Exception as e:                       # keep the failure in the record
            status = f"failed at t={m.t:.2f}: {e!r}"
        out["scores"][nf] = dict(status=status, by_time=row)
        print(f"  fluid Nx={nf}: {status}, {time.time()-t0:.0f}s  " +
              "  ".join(f"t={tt}: {r['score']:.4f} (max|dT|={r['max_abs']:.4f})" for tt, r in row.items()))
    pickle.dump(out, open(f"../data/oracle_{field}_{Nx}_{Nv}_{dt}.pkl", "wb"))


if __name__ == "__main__":
    main()
