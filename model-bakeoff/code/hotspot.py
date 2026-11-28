"""Tier-2 nonlinear problem: periodic, heated hot spot, Coulomb-scaled nu (lambda ~ T^2/n).
Maxwellian heating H(x) d^2f/dv^2 in the hot spot sustains a nonlocal heat front into cold plasma.
usage: python hotspot.py [field] [Nx Nv dt]"""
import numpy as np, pickle, time, sys
from vlb import VLB
from moments3 import Grid, Moments3, a_priori
from closures import Fourier, FluxLimited, LinearKernel, Grad4

P = dict(L=400.0, nu0=0.005, Tc=0.1, Th=1.0, pw=8, H0=0.005, vmax=6.5)
field = sys.argv[1] if len(sys.argv) > 1 else "poisson"
Nx, Nv, dt = (int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])) if len(sys.argv) > 4 else (256, 256, 0.05)
L = P["L"]
shape = lambda x: ((1+np.cos(2*np.pi*(x-L/2)/L))/2)**P["pw"]
T0 = lambda x: P["Tc"] + (P["Th"]-P["Tc"])*shape(x)
heat = lambda x, t: P["H0"]*shape(x)
times = [0, 10, 25, 50, 100]

def main():
    s = VLB(L, Nx, Nv, P["vmax"], nu0=P["nu0"], nu_model="coulomb", field=field, heating=heat)
    s.set_maxwellian(1.0, 0.0, T0(s.x))
    t0 = time.time(); truth = []; diag = []
    for tt in times:
        while s.t < tt - 1e-9:
            s.step(dt)
        m = s.moments(); m["E"] = s.efield(m["n"]); m["t"] = s.t
        truth.append({k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in m.items()})
    print(f"VLB {field} Nx={Nx} Nv={Nv} dt={dt}: {time.time()-t0:.0f}s, min f={s.f.min():.2e}, "
          f"max T={truth[-1]['T'].max():.3f}, tail f(vmax)/f max={abs(s.f[:, [0, -1]]).max()/s.f.max():.1e}")
    out = dict(x=s.x, v=s.v, truth=truth, f_end=s.f.copy(), params=dict(P, field=field, Nx=Nx, Nv=Nv, dt=dt))
    if len(sys.argv) <= 4:
        g = Grid(L, Nx, P["nu0"], "coulomb", field)
        out["fluid"], out["apriori"] = {}, {}
        for C in [Fourier(), FluxLimited(0.1), LinearKernel(), Grad4()]:
            t0 = time.time()
            m = Moments3(g, C, heating=heat); m.set_state(1.0, 0.0, T0(g.x))
            out["fluid"][C.name] = m.run(times[-1], times[1:])
            out["apriori"][C.name] = [a_priori(C, g, sn) for sn in truth]
            print(f"  {C.name}: {time.time()-t0:.0f}s")
    pickle.dump(out, open(f"../data/hotspot_{field}_{Nx}_{Nv}_{dt}.pkl", "wb"))

if __name__ == "__main__":
    main()
