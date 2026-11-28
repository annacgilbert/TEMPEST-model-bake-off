import numpy as np
from vlb import VLB, run
from linear_theory import linear_history
k=0.05; L=2*np.pi/k; eps=1e-3; kl=0.03; nu=k/kl; tend=300.
tl=np.linspace(0,tend,1001); dT,_=linear_history(k,nu,eps,tl,N=500)
for Nv,dt in [(160,0.1),(160,0.05),(320,0.1),(160,0.025)]:
    s=VLB(L,32,Nv,7.0,nu0=nu); s.set_maxwellian(1.0,0.0,1+eps*np.cos(k*s.x))
    sn=run(s,tend,dt,every=int(10/dt))
    t=np.array([a["t"] for a in sn]); Th=np.array([2*np.real(np.fft.fft(a["T"])[1])/s.Nx for a in sn])
    print(Nv,dt, np.max(np.abs(Th-np.interp(t,tl,dT.real)))/eps, Th[-1]/eps, np.interp(tend,tl,dT.real)/eps)
