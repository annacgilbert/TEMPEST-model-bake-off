"""p4_inloop.py -- ChainClosure with a few dimensionless knobs, tuned with the fluid solver
in the loop (derivative-free, on the a posteriori T error of the train_* cases).

The q equation and the linear chain closure of r - r_M are those of my_closures.ChainClosure.
With A = (1/2)(r - r_M), w = q/(p sqrt(T)) (heat flux over free streaming) and
h = Kn^2/(1 + Kn^2), Kn = lam d ln T/dx (steepness), the family is

    A = -F + beta q^2/p,
    F_hat(k) = sum_j m(|k| lam_j) S_j exp(-i k x_j),      S = chi dq/dx (1 + d w^2)/(1 + g h),

with chi = T/nu and m = G/kappa^2 the chain kernel.  The three knobs of the recommended entry:

    beta  coefficient of a quadratic kurtosis term q^2/p.  In the q equation it is a
          self-advection of q at speed 2 beta q/p = 2 beta w v_t (carriers streaming down
          the gradient); ChainClosure has no such term and its fronts lag.
    g     weakening of the chain (tail-damping) flux where the profile is steep on the
          scale of the local mean free path, by 1/(1 + g) as Kn -> infinity.
    d     strengthening of the same flux where q approaches free streaming.

All three are zero in ChainClosure.  Each multiplies a term that is O(eps^2) for a
perturbation of size eps, so the linear tier is unchanged (checked: identical to 5 digits).

Other knobs kept in the class because they were tried (all zero in the entries):
    a      lam -> lam (1 + a h) inside the kernel (nearly degenerate with g)
    gamma  S -> S/(1 + gamma w^2) (optimizer wanted gamma < 0, next to a blow-up at
           gamma w^2 = -1; replaced by d)
    d1     as d with |w| in place of w^2
    betaK  beta -> beta (1 + betaK h)
    theta  0 = source-point, 1 = field-point mean free path in the kernel
    c      beta q^2/p delocalized over c mean free paths
    upwind Rusanov dissipation on the quadratic term

Tuned values are in p4_inloop_params.json (3 knobs) and p4_inloop_params_2knob.json, both
written by p4_inloop_tune.py, which documents the objective and the optimizer.
"""
import os, json
import numpy as np
from moments3 import Closure

_HERE = os.path.dirname(os.path.abspath(__file__))


def chain_G(kappa, Nterms=2000):
    """G(kappa) = 2 i kappa R_4(kappa) for nu = v_t = 1 (same as my_closures.chain_G)."""
    kappa = np.atleast_1d(np.asarray(kappa, float)); out = np.empty_like(kappa)
    for i, k in enumerate(kappa):
        R = 0.0
        for m in range(Nterms, 3, -1):
            R = -1j*k*np.sqrt(m)/(m + 1j*k*np.sqrt(m + 1)*R)
        out[i] = np.real(2j*k*R)
    return out


_TAB = {}
def _table():
    if not _TAB:
        tab = np.logspace(-4, 4, 400)
        _TAB["log"], _TAB["m"] = np.log(tab), chain_G(tab)/tab**2
    return _TAB["log"], _TAB["m"]


class KnobChain(Closure):
    """The family.  Subclasses set the knobs (all zero = ChainClosure)."""
    name = "Chain + knobs"
    n_aux = 1
    beta = 0.0; betaK = 0.0; a = 0.0; g = 0.0; gamma = 0.0; d = 0.0; d1 = 0.0; c = 0.0; theta = 0.0; upwind = 0.0

    def setup(self, g, s):
        self.logtab, self.mtab = _table()
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.kabs = np.abs(g.k)
        self._vq = 0.0; self._amp = 1.0
    def init_aux(self, g, s):
        return np.zeros((1, g.Nx))
    def heat_flux(self, g, s, aux):
        return aux[0]
    def _h(self, g, s):
        """Steepness measure h = Kn^2/(1 + Kn^2), Kn = lam d ln T/dx; O(eps^2) when linear."""
        kn2 = (s.lam*g.ddx(np.log(s.T)))**2
        return kn2/(1 + kn2)
    def _dF(self, g, s, q):
        """d/dx of the chain flux F."""
        S = s.T/s.nu*g.ddx_spectral(q)
        lam = s.lam
        if self.gamma != 0.0:
            S = S/(1 + self.gamma*(q/(s.p*np.sqrt(s.T)))**2)
        if self.d != 0.0 or self.d1 != 0.0:
            w = q/(s.p*np.sqrt(s.T))
            self._amp = 1 + self.d*w*w + self.d1*np.abs(w)
            S = S*self._amp
        if self.g != 0.0 or self.a != 0.0:
            h = self._h(g, s)
            S = S/(1 + self.g*h)
            lam = lam*(1 + self.a*h)
        kl = self.kabs[None, :]*lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        Fh = 0.0
        if self.theta != 1.0:
            Fh = (1 - self.theta)*(m*self.phase*S[:, None]).sum(0)
        if self.theta != 0.0:
            Ffld = np.real((m*np.conj(self.phase)*np.fft.fft(S)[None, :]).sum(1))/g.Nx
            Fh = Fh + self.theta*np.fft.fft(Ffld)
        return np.real(np.fft.ifft(1j*g.k*Fh))
    def _dN(self, g, s, q):
        """d/dx of the quadratic term beta q^2/p (central; optional Rusanov dissipation)."""
        if self.beta == 0.0:
            return 0.0
        b = self.beta if self.betaK == 0.0 else self.beta*(1 + self.betaK*self._h(g, s))
        N = b*q*q/s.p
        self._vq = np.max(2*np.abs(b*q)/s.p)
        if self.c != 0.0:        # delocalize the quadratic term over c mean free paths of the source point
            kl = np.maximum(self.kabs[None, :]*(self.c*s.lam)[:, None], 1e-4)
            m = np.interp(np.log(kl), self.logtab, self.mtab)
            N = np.real(np.fft.ifft((m*self.phase*N[:, None]).sum(0)))
        d = g.ddx(N)
        if self.upwind:
            a = 2*abs(b*q/s.p); af = np.maximum(a, np.roll(a, -1))     # face i+1/2
            D = 0.5*self.upwind*af*(np.roll(q, -1) - q)
            d = d - (D - np.roll(D, 1))/g.dx
        return d
    def aux_rhs(self, g, s, aux):
        q = aux[0]
        return (-g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q
                + self._dF(g, s, q) - self._dN(g, s, q))[None, :]
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        Gmax = np.interp(np.log(np.maximum(kmax*s.lam, 1e-4)), self.logtab, self.mtab)*(kmax*s.lam)**2
        # self._vq: propagation speed 2 beta |q|/p of the quadratic term at the last stage
        # self._amp: amplitude factor (1 + d w^2) on the chain damping at the last stage
        return min(0.4*g.dx/(np.max(abs(s.u) + 3*np.sqrt(s.T)) + self._vq), 0.8/np.max(s.nu*(3 + Gmax*self._amp)))


def make(**knobs):
    """A KnobChain subclass with the given knobs (used by the tuning script)."""
    return type("KnobChain_x", (KnobChain,), dict(knobs))


def _load(fname):
    return json.load(open(os.path.join(_HERE, fname)))["knobs"]


class TunedChain(KnobChain):
    """Recommended entry: beta, g, d tuned in the loop on all six train cases."""
    name = "Chain + q^2/p, in-loop tuned (beta, g, d)"
    locals().update(_load("p4_inloop_params.json"))


class TunedChain2(KnobChain):
    """Two knobs (beta, g) tuned in the loop on all six train cases."""
    name = "Chain + q^2/p, in-loop tuned (beta, g)"
    locals().update(_load("p4_inloop_params_2knob.json"))


class QuadChain(KnobChain):
    """One knob: beta = 3 (the scan minimum on train), everything else as ChainClosure."""
    name = "Chain + 3 q^2/p"
    beta = 3.0


class Knobs0(KnobChain):
    """All knobs off: must reproduce ChainClosure exactly."""
    name = "Chain (knobs off)"
