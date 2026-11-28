"""p2_hybrid.py -- hybrid correction of ChainClosure's model of r - r_M.

ChainClosure closes D = (r - r_M)/2 with the STATIC linear response of Hermite modes
m >= 4 to q.  The defect of that model on the truth histories (see the report) is not a
function of the instantaneous state: it is (a) the memory of the m = 4 mode and (b) two
quadratic terms that follow exactly from the 4th central moment equation of VLB,

    dD/dt + d(u D)/dx + 4 D du/dx + 4 T dq/dx + 10 q dT/dx - 4 (q/n) dp/dx + dS/dx = -4 nu D,

where S = (1/2)(5th central moment) - 10 T q is the pure m = 5 Hermite piece (the heating
term cancels identically).  DefectChain therefore carries the defect as its own field:
aux = (q, D); q obeys the exact q equation with this D, and D obeys the equation above
with S closed by the static chain response of modes m >= 5 in the same conservation
form ChainClosure uses for m >= 4:

    S = -F5,   F5_hat(k) = sum_j m5(|k| lam_j) [chi dD/dx]_j exp(-i k x_j),
    m5(kappa) = i sqrt(5) R_5(kappa)/kappa,   chi = T/nu.

In the static, small-amplitude limit D -> D_chain, so ChainClosure (and Fourier) are
recovered.  An optional learned correction multiplies the m >= 5 flux (see `corr`).
"""
import os
import numpy as np
from moments3 import Closure

HERE = os.path.dirname(os.path.abspath(__file__))


def chain_Gm(kappa, m0, Nterms=2000):
    """nu-normalised damping that modes m >= m0 exert on mode m0 - 1 (static response):
    G = i kappa sqrt(m0) R_m0(kappa).  m0 = 4 is ChainClosure's G."""
    kappa = np.atleast_1d(np.asarray(kappa, float)); out = np.empty_like(kappa)
    for i, k in enumerate(kappa):
        R = 0.0
        for m in range(Nterms, m0 - 1, -1):
            R = -1j*k*np.sqrt(m)/(m + 1j*k*np.sqrt(m + 1)*R)
        out[i] = np.real(1j*k*np.sqrt(m0)*R)
    return out


class DefectChain(Closure):
    name = "Chain + evolved defect (m=4 dynamic)"
    n_aux = 2
    quad = 1.0          # coefficient of the exact quadratic terms (1 = exact)
    flow = 1.0
    def setup(self, g, s):
        tab = np.logspace(-4, 4, 400)
        self.logtab, self.mtab = np.log(tab), chain_Gm(tab, 5)/tab**2
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.kabs = np.abs(g.k)
    def init_aux(self, g, s):
        return np.zeros((2, g.Nx))
    def heat_flux(self, g, s, aux):
        return aux[0]
    def _dflux(self, g, s, D):
        chi = s.T/s.nu
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        Fh = (m*self.phase*(chi*g.ddx_spectral(D))[:, None]).sum(0)
        return np.real(np.fft.ifft(1j*g.k*Fh))
    def aux_rhs(self, g, s, aux):
        q, D = aux
        dq = -g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q - g.ddx(D)
        dD = (-self.flow*(g.ddx(s.u*D) + 4*D*g.ddx(s.u)) - 4*s.T*g.ddx(q)
              - self.quad*(10*q*g.ddx(s.T) - 4*q*g.ddx(s.p)/s.n) - 4*s.nu*D + self._dflux(g, s, D))
        return np.array([dq, dD])
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        Gmax = np.interp(np.log(np.maximum(kmax*s.lam, 1e-4)), self.logtab, self.mtab)*(kmax*s.lam)**2
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(s.nu*(4 + Gmax)))


class DefectChainLinear(DefectChain):
    """Ablation: memory only, without the quadratic terms."""
    name = "Chain + evolved defect, no quadratic terms"
    quad = 0.0


def _hermite_tables(N):
    """c[k, j]: He_k(x) = sum_j c[k, j] x^j (probabilists');  d = inverse: x^k = sum_j d[k, j] He_j."""
    c = np.zeros((N + 1, N + 1)); c[0, 0] = 1.0
    if N >= 1: c[1, 1] = 1.0
    for k in range(1, N):
        c[k + 1, 1:] = c[k, :-1]; c[k + 1] -= k*c[k - 1]
    return c, np.linalg.inv(c)


class HermiteChain(Closure):
    """General form of the same construction: evolve the pure Hermite moments
    h_k = int He_k(w/sqrt(T)) T^(k/2) f dw, k = 3..K (h_3 = 2q, h_4 = 2D), with the exact
    nonlinear central-moment equations of VLB, and close h_{K+1} with the static chain
    response of modes m >= K+1 in conservation form.  K = 3 is ChainClosure, K = 4 is
    DefectChain (up to how products are differenced).  Heating never appears: it cancels
    identically in every pure Hermite moment."""
    K = 5
    n_aux = 3
    name = "Hermite chain K=5"
    def setup(self, g, s):
        K = self.K
        tab = np.logspace(-4, 4, 400)
        self.logtab, self.mtab = np.log(tab), chain_Gm(tab, K + 1)/tab**2
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.kabs = np.abs(g.k)
        self.c, self.d = _hermite_tables(K + 1)
        he_root = {3: 2.34, 4: 2.86, 5: 3.33, 6: 3.75, 7: 4.15, 8: 4.52}
        self.vmax = max(3.0, he_root.get(K + 1, 5.0))
    def init_aux(self, g, s):
        return np.zeros((self.K - 2, g.Nx))
    def heat_flux(self, g, s, aux):
        return 0.5*aux[0]
    def _tail(self, g, s, hK):
        """h_{K+1} = -F and its x-derivative (spectral)."""
        chi = s.T/s.nu
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        Fh = (m*self.phase*(chi*g.ddx_spectral(hK))[:, None]).sum(0)
        return -np.real(np.fft.ifft(Fh)), -np.real(np.fft.ifft(1j*g.k*Fh))
    def aux_rhs(self, g, s, aux):
        K, c, d = self.K, self.c, self.d
        n, u, T, nu = s.n, s.u, s.T, s.nu
        z = np.zeros_like(n)
        tail, dtail = self._tail(g, s, aux[-1])
        h = [n, z, z] + list(aux)                                   # h_0..h_K (tail handled apart)
        sT = np.sqrt(T)
        # central moments M_0..M_{K+1} (M_{K+1} without its pure Hermite piece)
        M = [sum(d[k, j]*sT**(k - j)*h[j] for j in range(0, min(k, K) + 1) if d[k, j] != 0) + z for k in range(K + 2)]
        ux, px = g.ddx(u), g.ddx(s.p)
        dM = []
        for k in range(K + 1):
            r = -g.ddx(u*M[k]) - g.ddx(M[k + 1]) - k*ux*M[k] - k*nu*M[k]
            if k == K: r = r - dtail
            if k >= 1: r = r + k*M[k - 1]*px/n
            if k >= 2: r = r + k*(k - 1)*nu*T*M[k - 2]
            dM.append(r)
        dT = (dM[2] - T*dM[0])/n
        out = []
        for k in range(3, K + 1):
            r = z.copy()
            for j in range(k + 1):
                if c[k, j] == 0: continue
                e = 0.5*(k - j)
                r = r + c[k, j]*(T**e*dM[j] + (e*T**(e - 1)*dT*M[j] if e > 0 else 0.0))
            out.append(r)
        return np.array(out)
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        Gmax = np.interp(np.log(np.maximum(kmax*s.lam, 1e-4)), self.logtab, self.mtab)*(kmax*s.lam)**2
        return min(0.4*g.dx/np.max(abs(s.u) + self.vmax*np.sqrt(s.T)), 0.8/np.max(s.nu*(self.K + Gmax)))


class Hermite3(HermiteChain):
    K = 3; n_aux = 1; name = "Hermite chain K=3"
class Hermite4(HermiteChain):
    K = 4; n_aux = 2; name = "Hermite chain K=4"
class Hermite5(HermiteChain):
    K = 5; n_aux = 3; name = "Hermite chain K=5"
class Hermite6(HermiteChain):
    K = 6; n_aux = 4; name = "Hermite chain K=6"
class Hermite8(HermiteChain):
    K = 8; n_aux = 6; name = "Hermite chain K=8"


class HybridChain(DefectChain):
    """DefectChain plus a small learned, nonlinearity-activated correction, all in
    conservation form and all vanishing as the amplitude goes to zero:

      a_tail : the m >= 5 flux of D is multiplied at the source point by 1 + a_tail*phi
      a_q    : a fraction a_q*phi of ChainClosure's static m >= 4 flux of q is added back
               (a nonlocal, flux-form damping of q; never a free source)
      phi    : dimensionless activation built from qh = q/(p sqrt(T)) and Dh = D/(p T):
               phi = wq*qh^2 + wD*max(Dh, 0)   (even under x -> -x)

    Parameters are class attributes; fitted subclasses set them."""
    name = "Hybrid chain"
    a_tail = 0.0; a_q = 0.0; wq = 0.0; wD = 1.0; phimax = 2.0
    def setup(self, g, s):
        DefectChain.setup(self, g, s)
        tab = np.exp(self.logtab)
        self.m4tab = chain_Gm(tab, 4)/tab**2
    def _phi(self, s, q, D):
        qh = q/(s.p*np.sqrt(s.T)); Dh = D/(s.p*s.T)
        return np.minimum(self.wq*qh**2 + self.wD*np.maximum(Dh, 0.0), self.phimax)
    def aux_rhs(self, g, s, aux):
        q, D = aux
        phi = self._phi(s, q, D)
        self._phi_seen = phi                     # for dt_limit (the step size uses the latest activation)
        chi = s.T/s.nu
        kl = self.kabs[None, :]*s.lam[:, None]; nz = kl > 0; lkl = np.log(kl[nz])
        m5 = np.ones_like(kl); m5[nz] = np.interp(lkl, self.logtab, self.mtab)
        Fh = (m5*self.phase*((1 + self.a_tail*phi)*chi*g.ddx_spectral(D))[:, None]).sum(0)
        dF5 = np.real(np.fft.ifft(1j*g.k*Fh))
        dq = -g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q - g.ddx(D)
        if self.a_q != 0.0:
            m4 = np.ones_like(kl); m4[nz] = np.interp(lkl, self.logtab, self.m4tab)
            Fq = (m4*self.phase*(self.a_q*phi*chi*g.ddx_spectral(q))[:, None]).sum(0)
            dq = dq + np.real(np.fft.ifft(1j*g.k*Fq))
        dD = (-(g.ddx(s.u*D) + 4*D*g.ddx(s.u)) - 4*s.T*g.ddx(q)
              - (10*q*g.ddx(s.T) - 4*q*g.ddx(s.p)/s.n) - 4*s.nu*D + dF5)
        return np.array([dq, dD])
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx; lk = np.log(np.maximum(kmax*s.lam, 1e-4)); k2 = (kmax*s.lam)**2
        phi = 1.5*getattr(self, "_phi_seen", 0.0) + 0.05      # margin: phi may grow within a step
        G5 = np.interp(lk, self.logtab, self.mtab)*k2*(1 + abs(self.a_tail)*phi)
        G4 = np.interp(lk, self.logtab, self.m4tab)*k2*abs(self.a_q)*phi
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(s.nu*(4 + G5)), 0.8/np.max(s.nu*(3 + G4)))


class HybridChainFit(HybridChain):
    """HybridChain with the two coefficients chosen on the train cases by a posteriori T
    error (coarse grid: p2_hybrid_fit.py, results in p2_hybrid_scan.txt) and selected on the val cases."""
    name = "Hybrid chain (a_q=2, a_tail=2)"
    a_q = 2.0; a_tail = 2.0; wq = 0.0; wD = 1.0; phimax = 2.0
