"""
closures.py -- baseline closures for the sprint.  Entries follow the same pattern.

  Fourier         q = -kappa_F dT/dx,  kappa_F = n T/(2 nu)      (Chapman--Enskog, 1st order)
  FluxLimited     harmonic limiter on Fourier, q_fs = n T^{3/2}
  LinearKernel    q = K * q_F, K(k) = exact linear VLB response at a reference mean free path
                  (the LMV/SNB idea: delocalize the local flux with a kernel)
  Grad4           evolves q with the 4th moment closed by its Maxwellian value r = 3 p^2/n
                  (= Hermite truncation after c_3); a stateful closure, shows the aux interface
"""
import numpy as np
from moments3 import Closure
from linear_theory import kappa_static


class Fourier(Closure):
    name = "Fourier"
    def heat_flux(self, g, s, aux):
        return -s.kappaF*g.ddx(s.T)
    def dt_limit(self, g, s):
        chi = 2*s.kappaF/s.n
        return 0.3*g.dx**2/np.max(chi)


class FluxLimited(Fourier):
    def __init__(self, f=0.1):
        self.f = f; self.name = f"Flux-limited (f={f})"
    def heat_flux(self, g, s, aux):
        qF = -s.kappaF*g.ddx(s.T)
        qfs = s.n*s.T**1.5
        return qF/(1 + abs(qF)/(self.f*qfs))


class LinearKernel(Fourier):
    """q_hat(k) = [kappa(k lam_ref)/kappa_F] * qF_hat(k), lam_ref from the initial mean state."""
    name = "Linear kernel"
    def __init__(self, lam_ref=None):
        self.lam_ref = lam_ref
    def setup(self, g, s):
        if self.lam_ref is None:
            Tm = np.mean(s.T); nm = np.mean(s.n)
            self.lam_ref = np.sqrt(Tm)/g.nu(np.array([nm]), np.array([Tm]))[0]
        kl = abs(g.k)*self.lam_ref
        K = np.ones_like(kl)
        nz = kl > 0
        tab = np.logspace(-4, 4, 400)
        K[nz] = np.interp(np.log(kl[nz]), np.log(tab), kappa_static(tab))
        self.K = K
    def heat_flux(self, g, s, aux):
        qF = -s.kappaF*g.ddx(s.T)
        return np.real(np.fft.ifft(self.K*np.fft.fft(qF)))


class Grad4(Closure):
    """dq/dt + d(u q)/dx + 3 q du/dx + (3/2) p dT/dx = -3 nu q   (r closed at r_M = 3p^2/n)."""
    name = "Grad (4-moment)"
    n_aux = 1
    def init_aux(self, g, s):
        return (-s.kappaF*g.ddx(s.T))[None, :]
    def heat_flux(self, g, s, aux):
        return aux[0]
    def aux_rhs(self, g, s, aux):
        q = aux[0]
        return (-g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q)[None, :]
    def dt_limit(self, g, s):
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(3*s.nu))
