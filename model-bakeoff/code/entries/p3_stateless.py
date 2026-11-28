"""p3_stateless.py -- stateless (no aux) nonlocal heat-flux closures with a learned kernel.

    q_hat(k) = sum_j [ K0 (1 + cA) qF_j  +  K1 cB qFdot_j ] exp(-i k x_j)

    kap = |k| lam_j,   a = nu_j (3 + G(kap)),   G = chain_G (exact Hermite chain, m >= 4)
    K0  = 3/(3+G) (1 - exp(-a t))             exact static kernel x start-up factor: the
                                              response of the chain-closed q equation to a
                                              drive switched on at t = 0 (q(0) = 0, Maxwellian)
    K1  = -3 nu_j [1 - exp(-a t)(1 + a t)]/a^2   response to a drive that changes linearly in time
    qF  = -kappa_F dT/dx,   qFdot = d qF/dt estimated from the fluid equations themselves:
          Tdot = -u T_x - 2 T u_x - (2/n) d q0/dx   (q0 = the K0 flux; heating is not visible)
    cA, cB = learned corrections, linear in Gaussian bumps in log10(kap) times
          {1, exp(-a t)} (x {1, Kn/(1+Kn)} for cA, Kn = lam |T_x| / T at the source point).
          Every bump carries kap^2/(kap^2 + 0.03^2), and K1 -> -1/(3 nu), so q -> Fourier as
          lam/L -> 0 by construction.

Weights: p3_stateless_<name>.npz, fitted by p3_stateless_train.py on train cases (ridge).
"""
import os
import numpy as np
from moments3 import Closure
from my_closures import chain_G

HERE = os.path.dirname(os.path.abspath(__file__))
_TAB = np.logspace(-4, 4, 400)
_LT, _GT = np.log(_TAB), None
CENT = np.arange(-1.5, 2.6, 0.5)
WIDTH = 0.4


def Gof(kl):
    global _GT
    if _GT is None:
        _GT = chain_G(_TAB)
    out = np.zeros_like(kl); nz = kl > 0
    out[nz] = np.interp(np.log(kl[nz]), _LT, _GT)
    return out


def parts(g, s, t, use_t=True, cent=None, k0=0.03):
    """Pieces shared by training and inference."""
    Tx = g.ddx(s.T)
    qF = -s.kappaF*Tx
    kl = np.abs(g.k)[None, :]*s.lam[:, None]
    Gk = Gof(kl); a = s.nu[:, None]*(3 + Gk)
    at = a*t if use_t else np.full_like(a, 50.0)
    e = np.exp(-np.minimum(at, 50.0))
    K0 = 3/(3 + Gk)*(1 - e)
    K1 = -3*s.nu[:, None]*(1 - e*(1 + at))/a**2
    lk = np.log10(np.maximum(kl, 1e-12)); damp = kl**2/(kl**2 + k0**2)
    psis = [damp*np.exp(-0.5*((lk - c)/WIDTH)**2) for c in (CENT if cent is None else cent)]
    Kn = s.lam*np.abs(Tx)/s.T
    return dict(qF=qF, Tx=Tx, K0=K0, K1=K1, e=e, psis=psis, mods=[np.ones_like(Kn), Kn/(1 + Kn)])


def ksum(phase, W):
    return np.real(np.fft.ifft((W*phase).sum(0)))


def qFdot(g, s, P, q0):
    Td = -s.u*P["Tx"] - 2*s.T*g.ddx(s.u) - (2/s.n)*g.ddx(q0)
    return -2.5*(Td/s.T)*s.kappaF*P["Tx"] - s.kappaF*g.ddx(Td)


def corrA(P, cA):
    """cA shape (len(CENT), 2, 2): bump, time factor {1, e}, modifier {1, Kn/(1+Kn)}."""
    c = 0.0
    for i, psi in enumerate(P["psis"]):
        for j, tf in enumerate((1.0, P["e"])):
            c = c + psi*tf*(cA[i, j, 0] + cA[i, j, 1]*P["mods"][1][:, None])
    return c


def corrB(P, cB0, cB):
    c = cB0
    for i, psi in enumerate(P["psis"]):
        c = c + psi*(cB[i, 0] + cB[i, 1]*P["e"])
    return c


class _Kernel(Closure):
    weights = None          # npz name; None = theory only
    use_t = True
    name = "stateless kernel"
    def setup(self, g, s):
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.cA = self.cB = None; self.cB0 = 0.0; self.cent = None; self.k0 = 0.03
        if self.weights:
            w = np.load(os.path.join(HERE, self.weights))
            self.cA = w["cA"] if "cA" in w else None
            if "cent" in w:
                self.cent, self.k0 = w["cent"], float(w["k0"])
            if "cB" in w:
                self.cB, self.cB0 = w["cB"], float(w["cB0"])
        Gof(np.ones(1))
    def heat_flux(self, g, s, aux):
        P = parts(g, s, s.t, self.use_t, self.cent, self.k0)
        W0 = P["K0"]*P["qF"][:, None]
        if self.cB is None:
            if self.cA is not None:
                W0 = W0*(1 + corrA(P, self.cA))
            return ksum(self.phase, W0)
        q0 = ksum(self.phase, W0)
        if self.cA is not None:
            W0 = W0*(1 + corrA(P, self.cA))
        W = W0 + P["K1"]*corrB(P, self.cB0, self.cB)*qFdot(g, s, P, q0)[:, None]
        return ksum(self.phase, W)
    def dt_limit(self, g, s):
        # explicit limit of the nonlocal conduction: rate = k_eff^2 chi K0(k lam), k_eff <= 1/dx
        kk = np.array([0.125, 0.25, 0.5, 1.0])[None, :]/g.dx
        K = 3/(3 + Gof(kk*s.lam[:, None]))
        rate = np.max(kk**2*(s.T/s.nu)[:, None]*K)
        return 0.25/rate


class TimeKernel(_Kernel):
    """Theory only: LocalKernel times the start-up factor.  No fitted numbers."""
    name = "local kernel x start-up (stateless, uses t)"


class StaticKernel(_Kernel):
    """LocalKernel with the looser time step (check of dt_limit only)."""
    name = "local kernel (stateless)"
    use_t = False


class LearnedA(_Kernel):
    name = "learned kernel shape (stateless, uses t)"
    weights = "p3_stateless_A.npz"


class LearnedAB(_Kernel):
    name = "learned kernel + drive-rate term (stateless, uses t)"
    weights = "p3_stateless_AB.npz"


# ---------------------------------------------------------------------------------------
# Pointwise learned correction on nonlocal features (small MLP, numpy forward pass)
#
#   q = q_base + q_fs d(h) N_odd(z),      q_fs = n T^{3/2},
#   z = asinh(20 [qF, q_LK, q_tLK, q_B]/q_fs), u/sqrt(T)   (odd under x -> -x)
#       clip(log(nu t)), asinh(u_x/nu)                      (even)
#   N_odd(z) = [N(z_odd, z_even) - N(-z_odd, z_even)]/2     exact mirror symmetry
#   h = (|q_tLK| + |qF|)/q_fs,  d = h^2/(h^2 + 0.03^2)      correction is O(h) relative to
#                                                           Fourier, so it vanishes as lam/L -> 0
# q_LK = static local kernel, q_tLK = with start-up factor, q_B = drive-rate flux (K1 qFdot).
# ---------------------------------------------------------------------------------------
H0 = 0.03


def mlp_features(g, s, t, phase, use_t=True, cent=None, k0=0.03):
    P = parts(g, s, t, use_t, cent, k0)
    qfs = s.n*s.T**1.5
    K0s = 3/(3 + Gof(np.abs(g.k)[None, :]*s.lam[:, None]))
    lk = ksum(phase, K0s*P["qF"][:, None])
    W0 = P["K0"]*P["qF"][:, None]
    tlk = ksum(phase, W0)
    qB = ksum(phase, P["K1"]*qFdot(g, s, P, tlk)[:, None])
    nut = s.nu*t if use_t else np.full_like(s.nu, 1e3)
    odd = np.array([np.arcsinh(20*f/qfs) for f in (P["qF"], lk, tlk, qB)] + [s.u/np.sqrt(s.T)]).T
    even = np.array([np.clip(np.log(np.maximum(nut, 1e-9)), -5, 5), np.arcsinh(g.ddx(s.u)/s.nu)]).T
    h = (np.abs(tlk) + np.abs(P["qF"]))/qfs
    return dict(P=P, W0=W0, tlk=tlk, odd=odd, even=even, qfs=qfs, d=h*h/(h*h + H0*H0))


def mlp_forward(net, odd, even):
    def f(o):
        x = (np.hstack([o, even]) - net["mu"])/net["sd"]
        for i in range(int(net["nl"])):
            x = x@net[f"W{i}"] + net[f"b{i}"]
            if i < int(net["nl"]) - 1:
                x = np.tanh(x)
        return x[:, 0]
    return 0.5*(f(odd) - f(-odd))


class _MLP(_Kernel):
    net = None
    def setup(self, g, s):
        _Kernel.setup(self, g, s)
        nets = self.net if isinstance(self.net, (list, tuple)) else [self.net]
        self.Ns = [dict(np.load(os.path.join(HERE, f))) for f in nets]     # several = ensemble mean
    def heat_flux(self, g, s, aux):
        F = mlp_features(g, s, s.t, self.phase, self.use_t, self.cent, self.k0)
        if self.weights:
            P = F["P"]; W = F["W0"]
            if self.cA is not None:
                W = W*(1 + corrA(P, self.cA))
            if self.cB is not None:
                W = W + P["K1"]*corrB(P, self.cB0, self.cB)*qFdot(g, s, P, F["tlk"])[:, None]
            base = ksum(self.phase, W)
        else:
            base = F["tlk"]
        corr = np.mean([mlp_forward(N, F["odd"], F["even"]) for N in self.Ns], axis=0)
        return base + F["qfs"]*F["d"]*corr


class MLPT(_MLP):
    name = "tLK + pointwise MLP (stateless, uses t)"
    net = "p3_stateless_mlpT.npz"


class MLPAB(_MLP):
    name = "learned kernel + pointwise MLP (stateless, uses t)"
    weights = "p3_stateless_AB.npz"
    net = "p3_stateless_mlpAB.npz"


class MLPAB_s1(MLPAB): net = "p3_stateless_mlpAB_s1.npz"
class MLPAB_s2(MLPAB): net = "p3_stateless_mlpAB_s2.npz"
class MLPAB_r3(MLPAB): net = "p3_stateless_mlpAB_r3.npz"
class MLPAB_h12(MLPAB): net = "p3_stateless_mlpAB_h12.npz"


class MLPAB_ens(MLPAB):
    """Mean of three seeds (0, 1, 2) of the MLP correction on the learned kernel."""
    name = "learned kernel + MLP ensemble (stateless, uses t)"
    net = ("p3_stateless_mlpAB.npz", "p3_stateless_mlpAB_s1.npz", "p3_stateless_mlpAB_s2.npz")


class LearnedAB_noT(_Kernel):
    """Ablation: the same learned kernel fitted and run without the time argument."""
    name = "learned kernel + drive-rate term (stateless, no t)"
    weights = "p3_stateless_ABnoT.npz"
    use_t = False


# --- version 2: corrections confined to kap >~ 0.3 (bump centres 10^-0.5 ... 10^2.5, damping
# kap^2/(kap^2 + 0.3^2), no uniform drive-rate coefficient).  Version 1 (LearnedAB, MLPAB*)
# has bumps at kap = 0.03, 0.1 that the hot-spot data do not constrain; its fitted kernel is
# NEGATIVE for 0.04 < kap < 0.15 and it fails the linear tier there.  Kept for the record.
class LearnedAB2(_Kernel):
    name = "learned kernel v2 + drive-rate term (stateless, uses t)"
    weights = "p3_stateless_AB2.npz"


class MLPAB2_ens(_MLP):
    name = "learned kernel v2 + MLP ensemble (stateless, uses t)"
    weights = "p3_stateless_AB2.npz"
    net = ("p3_stateless_mlpAB2_s0.npz", "p3_stateless_mlpAB2_s1.npz", "p3_stateless_mlpAB2_s2.npz")
class MLPAB2_s0(MLPAB2_ens): net = "p3_stateless_mlpAB2_s0.npz"
class MLPAB2_s1(MLPAB2_ens): net = "p3_stateless_mlpAB2_s1.npz"
class MLPAB2_s2(MLPAB2_ens): net = "p3_stateless_mlpAB2_s2.npz"
