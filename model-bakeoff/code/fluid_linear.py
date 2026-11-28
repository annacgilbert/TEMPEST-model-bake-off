import numpy as np, pickle, time
from moments3 import Grid, Moments3
from closures import Fourier, FluxLimited, LinearKernel, Grad4
k=0.05; L=2*np.pi/k; eps=1e-3
res={}
for kl,tend in [(0.03,1000.),(0.1,600.),(0.3,300.),(1.0,200.),(3.0,200.)]:
    nu=k/kl; res[kl]={}
    for C in [Fourier(), LinearKernel(), Grad4()]:
        g=Grid(L,64,nu); m=Moments3(g,C); m.set_state(1.0,0.0,1+eps*np.cos(k*g.x))
        t0=time.time()
        sn=m.run(tend,np.linspace(tend/200,tend,200))
        t=np.array([a["t"] for a in sn]); Th=np.array([2*np.real(np.fft.fft(a["T"])[1])/g.Nx for a in sn])
        res[kl][C.name]=(t,Th)
        print(kl,C.name,f"T(end)/eps={Th[-1]/eps:.3f}",f"{time.time()-t0:.1f}s")
pickle.dump(res,open("../data/fluid_linear.pkl","wb"))
