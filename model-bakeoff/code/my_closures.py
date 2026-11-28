"""my_closures.py -- closures under development for evaluate_plus.py.

ChainClosure ("derived" closure)
--------------------------------
Start from the exact equation for q (third central moment of the VLB equation):

    dq/dt + d(u q)/dx + 3 q du/dx + (3/2) p dT/dx + (1/2) d(r - r_M)/dx = -3 nu q,
    r_M = 3 p^2/n.

The only unknown is r - r_M.  Grad sets it to zero.  Here it is closed with the exact
linear response of the rest of the Hermite chain (modes m >= 4), in the same way the
exact static kappa(k) is built from modes m >= 3:

    a_4 = R_4(k) a_3,      R_m = -i k sqrt(m) / (nu m + i k sqrt(m+1) R_{m+1}).

For one Fourier mode this turns the unknown term into extra damping of q,

    (1/2) d(r - r_M)/dx   ->   nu G(k lam) q_hat,     G(kappa) = 2 i kappa R_4(kappa) >= 0,

with G ~ kappa^2 for kappa << 1 (a diffusion of q with chi = T/nu) and G ~ kappa for
kappa >> 1 (phase mixing at rate ~ k v_t, as in Hammett-Perkins).  The static limit of
the resulting q equation is kappa(k)/kappa_F = 3/(3 + G), which is the exact kappa(k).

For non-uniform plasma the term is kept in conservation form, as a nonlocal flux of q
built from each source point's own mean free path:

    (1/2)(r - r_M) = -F,    F_hat(k) = sum_j m(|k| lam_j) [chi dq/dx]_j exp(-i k x_j),
    m(kappa) = G(kappa)/kappa^2,   chi = T/nu,   lam = sqrt(T)/nu.

Kept exactly: the time derivative (memory), the flow terms, and the drive (3/2) p dT/dx.
Approximated: r - r_M, by linear theory about a local Maxwellian with local lam.
q starts at zero, which is exact for a Maxwellian initial condition.
"""
import numpy as np
from moments3 import Closure


def chain_G(kappa, Nterms=2000):
    """G(kappa) = 2 i kappa R_4(kappa) for nu = v_t = 1."""
    kappa = np.atleast_1d(np.asarray(kappa, float)); out = np.empty_like(kappa)
    for i, k in enumerate(kappa):
        R = 0.0
        for m in range(Nterms, 3, -1):
            R = -1j*k*np.sqrt(m)/(m + 1j*k*np.sqrt(m + 1)*R)
        out[i] = np.real(2j*k*R)
    return out


class ChainClosure(Closure):
    name = "Chain-closed q equation"
    n_aux = 1
    def setup(self, g, s):
        tab = np.logspace(-4, 4, 400)
        self.logtab, self.mtab = np.log(tab), chain_G(tab)/tab**2
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.kabs = np.abs(g.k)
    def init_aux(self, g, s):
        return np.zeros((1, g.Nx))
    def heat_flux(self, g, s, aux):
        return aux[0]
    def _flux(self, g, s, q):
        chi = s.T/s.nu
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        return (m*self.phase*(chi*g.ddx_spectral(q))[:, None]).sum(0)      # F_hat(k)
    def aux_rhs(self, g, s, aux):
        q = aux[0]
        dF = np.real(np.fft.ifft(1j*g.k*self._flux(g, s, q)))
        return (-g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q + dF)[None, :]
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        Gmax = np.interp(np.log(np.maximum(kmax*s.lam, 1e-4)), self.logtab, self.mtab)*(kmax*s.lam)**2
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(s.nu*(3 + Gmax)))
