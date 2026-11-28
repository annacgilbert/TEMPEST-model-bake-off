import numpy as np, time, pickle
from vlb import VLB, run
from linear_theory import linear_history
k = 0.05; L = 2*np.pi/k; eps = 1e-3
out = {}
for kl, tend in [(0.03, 1000.), (0.1, 600.), (0.3, 300.), (1.0, 200.), (3.0, 200.)]:
    nu = k/kl
    s = VLB(L, 32, 160, 7.0, nu0=nu)
    s.set_maxwellian(1.0, 0.0, 1+eps*np.cos(k*s.x))
    t0 = time.time()
    sn = run(s, tend, 0.05, every=40)
    t = np.array([a["t"] for a in sn])
    Th = np.array([2*np.real(np.fft.fft(a["T"])[1])/s.Nx for a in sn])
    qh = np.array([2*np.fft.fft(a["q"])[1]/s.Nx for a in sn])
    tl = np.linspace(0, tend, 2001)
    dT, q = linear_history(k, nu, eps, tl, N=500)
    err = np.max(np.abs(Th - np.interp(t, tl, dT.real)))/eps
    out[kl] = dict(t=t, Th=Th, qh=qh, tl=tl, dT=dT, q=q, nu=nu)
    print(f"k lam={kl}: nu={nu:.4f}, max|dT_vlb - dT_exact|/eps = {err:.2e}, T/T0(end)={Th[-1]/eps:.3f}, {time.time()-t0:.0f}s")
pickle.dump(out, open("../data/gate_linear.pkl", "wb"))
