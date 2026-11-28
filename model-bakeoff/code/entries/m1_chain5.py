"""m1_chain5.py -- five-moment chain closure: evolve q AND the fourth-moment excess, close the fifth.

Central moments M_k = int (v-u)^k f dv of the VLB equation
    f_t + v f_x - E f_v = nu d_v[(v-u) f + T f_v] + H f_vv
obey, for k >= 2 (M_0 = n, M_1 = 0, M_2 = p, M_3 = 2q, M_4 = r, M_5 = s),

    dM_k/dt + d(u M_k)/dx + dM_{k+1}/dx + k M_k du/dx - k M_{k-1} (1/n) dp/dx
        = -k nu M_k + k(k-1) (nu T + H) M_{k-2}.

k = 4:   r_t + (u r)_x + s_x + 4 r u_x - 8 q p_x/n = -4 nu (r - 3 p T) + 12 H p.
The heating DOES enter the r equation (12 H p), but it cancels exactly in the equation for
the excess D = r - r_M, r_M = 3 p^2/n = 3 p T, because r_M is heated at the same rate:
    (r_M)_t + (u r_M)_x + 4 r_M u_x + 12 T q_x = 12 H p.
With the Hermite-5 part of the fifth moment, sig = s - 20 T q (s = 20 T q when c_5 = 0),

    q_t + (u q)_x + 3 q u_x + (3/2) p T_x + (1/2) D_x                          = -3 nu q
    D_t + (u D)_x + 4 D u_x + 8 T q_x + 12 q T_x - 8 q T n_x/n + sig_x         = -4 nu D

Both are exact (no H, no E).  The only unknown is sig, closed by the static linear response
of Hermite modes m >= 5 (a_5 = R_5 a_4), with each source point's own mean free path:

    sig_x -> nu G5(k lam) D_hat,   G5(kappa) = i sqrt(5) kappa R_5(kappa) >= 0,
    sig = -F5,  F5_hat(k) = sum_j m5(|k| lam_j) [chi D_x]_j exp(-i k x_j),  m5 = G5/kappa^2.

Static limit: G4 = 4 kappa^2/(4 + G5), i.e. the ChainClosure / exact kappa(k).
No fitted parameters.  q = D = 0 initially (Maxwellian start).
"""
import numpy as np
from moments3 import Closure


def chain_Gm(kappa, mlow, Nterms=2000):
    """Continued fraction R_mlow(kappa) for nu = v_t = 1 (complex)."""
    kappa = np.atleast_1d(np.asarray(kappa, float)); out = np.empty(kappa.shape, complex)
    for i, k in enumerate(kappa):
        R = 0.0
        for m in range(Nterms, mlow - 1, -1):
            R = -1j*k*np.sqrt(m)/(m + 1j*k*np.sqrt(m + 1)*R)
        out[i] = R
    return out


class Chain5(Closure):
    name = "5-moment chain (q, r-r_M evolved)"
    n_aux = 2
    spectral = True        # spectral x-derivatives for the local terms of the aux equations
    nonlin = True          # keep the nonlinear terms of the D equation
    sig_scale = 1.0        # 0 -> "Grad-5" truncation (sig = 0), for diagnosis
    def setup(self, g, s):
        tab = np.logspace(-4, 4, 400)
        G5 = np.real(1j*np.sqrt(5.0)*tab*chain_Gm(tab, 5))
        self.logtab, self.mtab = np.log(tab), G5/tab**2
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.kabs = np.abs(g.k)
    def init_aux(self, g, s):
        return np.zeros((2, g.Nx))
    def heat_flux(self, g, s, aux):
        return aux[0]
    def _d(self, g, f):
        return g.ddx_spectral(f) if self.spectral else g.ddx(f)
    def _flux(self, g, s, D):
        chi = s.T/s.nu
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        return (m*self.phase*(chi*g.ddx_spectral(D))[:, None]).sum(0)
    def sigma_x(self, g, s, D):
        return -np.real(np.fft.ifft(1j*g.k*self._flux(g, s, D)))*self.sig_scale
    def aux_rhs(self, g, s, aux):
        q, D = aux; d = lambda f: self._d(g, f)
        ux, Tx, qx = d(s.u), d(s.T), d(q)
        dq = -d(s.u*q) - 3*q*ux - 1.5*s.p*Tx - 0.5*d(D) - 3*s.nu*q
        dD = -8*s.T*qx - 4*s.nu*D - self.sigma_x(g, s, D)
        if self.nonlin:
            dD += -d(s.u*D) - 4*D*ux - 12*q*Tx + 8*q*s.T*d(s.n)/s.n
        else:
            dD += -d(s.u*D) - 4*D*ux
        return np.array([dq, dD])
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        Gmax = np.interp(np.log(np.maximum(kmax*s.lam, 1e-4)), self.logtab, self.mtab)*(kmax*s.lam)**2
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(s.nu*(4 + Gmax*self.sig_scale)))


class Chain5FD(Chain5):
    name = "5-moment chain, central differences"
    spectral = False


# ---- variants used to test the hierarchy (same continued fraction, no fitted parameters) ----
#
# Fifth-moment equation (exact, verified on kinetic histories; H cancels here as well):
#     sig_t + (u sig)_x + 5 sig u_x + 5 T D_x + 10 D T_x - 5 D T n_x/n - 40 q q_x/n + mu_x = -5 nu sig,
#     mu = M_6 - 15 n T^3 - 15 T D   (Hermite-6 part of the sixth central moment).

class _Kernel:
    """F_hat(k) = sum_j m(|k| lam_j) S_j exp(-i k x_j), m = G_mlow(kappa)/kappa^2, G_m = i sqrt(m) kappa R_m."""
    def __init__(self, g, mlow):
        tab = np.logspace(-4, 4, 400)
        G = np.real(1j*np.sqrt(mlow)*tab*chain_Gm(tab, mlow))
        self.logtab, self.mtab = np.log(tab), G/tab**2
        self.phase = np.exp(-1j*np.outer(g.x, g.k)); self.kabs = np.abs(g.k)
    def dx_flux(self, g, s, S):
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        return np.real(np.fft.ifft(1j*g.k*(m*self.phase*S[:, None]).sum(0)))
    def Gmax(self, g, s):
        kl = np.maximum(np.pi/g.dx*s.lam, 1e-4)
        return np.interp(np.log(kl), self.logtab, self.mtab)*kl**2


class Chain4N(Closure):
    """ChainClosure with the full quasi-static source of the D equation in the kernel:
    (1/2) D = -K4[(T q_x + (3/2) q T_x - q T n_x/n)/nu]   (ChainClosure keeps only T q_x)."""
    name = "4-moment chain, nonlinear source"
    n_aux = 1
    def setup(self, g, s): self.K = _Kernel(g, 4)
    def init_aux(self, g, s): return np.zeros((1, g.Nx))
    def heat_flux(self, g, s, aux): return aux[0]
    def aux_rhs(self, g, s, aux):
        q = aux[0]; d = g.ddx_spectral
        S = (s.T*d(q) + 1.5*q*d(s.T) - q*s.T*d(s.n)/s.n)/s.nu
        return (-g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q + self.K.dx_flux(g, s, S))[None, :]
    def dt_limit(self, g, s):
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(s.nu*(3 + self.K.Gmax(g, s))))


class Chain5N(Chain5):
    """Chain5 with the full quasi-static source of the sigma equation in the kernel:
    sig = -K5[(T D_x + 2 D T_x - D T n_x/n - 8 q q_x/n)/nu]."""
    name = "5-moment chain, nonlinear source"
    def setup(self, g, s):
        Chain5.setup(self, g, s); self.K = _Kernel(g, 5)
    def aux_rhs(self, g, s, aux):
        self._q = aux[0]
        return Chain5.aux_rhs(self, g, s, aux)
    def sigma_x(self, g, s, D):
        d = g.ddx_spectral; q = self._q
        S = (s.T*d(D) + 2*D*d(s.T) - D*s.T*d(s.n)/s.n - 8*q*d(q)/s.n)/s.nu
        return -self.K.dx_flux(g, s, S)


class Chain6(Closure):
    """Evolve q, D and sig exactly; close mu with modes m >= 6: mu = -K6[chi sig_x]."""
    name = "6-moment chain (q, D, sigma evolved)"
    n_aux = 3
    mu_scale = 1.0
    def setup(self, g, s): self.K = _Kernel(g, 6)
    def init_aux(self, g, s): return np.zeros((3, g.Nx))
    def heat_flux(self, g, s, aux): return aux[0]
    def aux_rhs(self, g, s, aux):
        q, D, sig = aux; d = g.ddx_spectral
        ux, Tx, qx, Dx, nx = d(s.u), d(s.T), d(q), d(D), d(s.n)
        dq = -d(s.u*q) - 3*q*ux - 1.5*s.p*Tx - 0.5*Dx - 3*s.nu*q
        dD = -d(s.u*D) - 4*D*ux - 8*s.T*qx - 12*q*Tx + 8*q*s.T*nx/s.n - d(sig) - 4*s.nu*D
        dsig = (-d(s.u*sig) - 5*sig*ux - 5*s.T*Dx - 10*D*Tx + 5*D*s.T*nx/s.n + 40*q*qx/s.n - 5*s.nu*sig
                + self.mu_scale*self.K.dx_flux(g, s, s.T/s.nu*d(sig)))
        return np.array([dq, dD, dsig])
    def dt_limit(self, g, s):
        return min(0.4*g.dx/np.max(abs(s.u) + 3.5*np.sqrt(s.T)), 0.8/np.max(s.nu*(5 + self.mu_scale*self.K.Gmax(g, s))))


class Chain5T(Chain5N):
    """Chain5N without the q q_x term in the kernel source:
        sig = -K5[(T D_x + 2 D T_x - D T n_x/n)/nu].
    The q q_x term is the one that makes Chain5N (and Chain6) lose high-k stability where
    |q| > 0.5 n T^(3/2); without it the aux system has no (aux) x d(aux)/dx product.
    This is a selective truncation chosen on the train cases, not a consistent expansion."""
    name = "5-moment chain, T-gradient source"
    def sigma_x(self, g, s, D):
        d = g.ddx_spectral
        return -self.K.dx_flux(g, s, (s.T*d(D) + 2*D*d(s.T) - D*s.T*d(s.n)/s.n)/s.nu)
