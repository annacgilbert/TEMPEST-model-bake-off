import numpy as np, time
from vlb import VLB, run
from linear_theory import linear_history

# Gate A: Landau damping, k lambda_D = 0.5, nu = 0  (gamma = -0.1533, omega = 1.4156)
k = 0.5; L = 2*np.pi/k
s = VLB(L, 32, 256, 8.0, nu0=0.0)
s.set_maxwellian(1+0.01*np.cos(k*s.x), 0.0, 1.0)
t0=time.time()
sn = run(s, 40.0, 0.05, every=2)
t = np.array([a["t"] for a in sn]); E1 = np.array([abs(np.fft.fft(a["E"])[1]) for a in sn])
# fit peaks
from scipy.signal import argrelmax
pk = argrelmax(E1)[0]; pk = pk[(t[pk]>5)&(t[pk]<35)]
g = np.polyfit(t[pk], np.log(E1[pk]), 1)[0]
w = np.pi/np.mean(np.diff(t[pk]))
print(f"Landau: gamma={g:.4f} (exact -0.1533), omega={w:.4f} (exact 1.4156), {time.time()-t0:.1f}s")

# Gate B: conservation with collisions, coulomb nu, large-amplitude T
L = 200.0
s = VLB(L, 64, 192, 7.0, nu0=0.05, nu_model="coulomb")
T0 = 0.25 + 0.75*((1+np.cos(2*np.pi*s.x/L))/2)**4
s.set_maxwellian(1.0, 0.0, T0)
m0 = s.moments(); ke0, fe0 = s.energy(); P0 = (m0["n"]*m0["u"]).sum()*s.dx; N0 = m0["n"].sum()*s.dx
t0=time.time()
for i in range(500): s.step(0.1)
m1 = s.moments(); ke1, fe1 = s.energy(); P1 = (m1["n"]*m1["u"]).sum()*s.dx; N1 = m1["n"].sum()*s.dx
print(f"Conservation over 500 steps ({time.time()-t0:.1f}s): dN/N={(N1-N0)/N0:.2e}, dP={(P1-P0):.2e}, dE/E={((ke1+fe1)-(ke0+fe0))/(ke0+fe0):.2e}, min f={s.f.min():.2e}")
