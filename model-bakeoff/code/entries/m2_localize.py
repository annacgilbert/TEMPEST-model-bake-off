"""m2_localize.py -- how the chain closure of r - r_M should be localized in non-uniform plasma.

Framework (same as my_closures.ChainClosure): q is evolved with its exact equation,

    dq/dt + d(u q)/dx + 3 q du/dx + (3/2) p dT/dx + (1/2) d(r - r_M)/dx = -3 nu q,

and (1/2)(r - r_M) = -F is closed with the static response of Hermite modes m >= 4.
No fitted parameters.  What is derived here is the form of F when n, T vary in x.

Derivation (u = 0 for brevity; M_m = int He_m((v-u)/vt) f dv, vt = sqrt(T), so that
q = vt^3 M_3 / 2 and r - r_M = vt^4 M_4).  Taking He_m moments of the VLB equation in the
LOCAL Hermite basis gives, exactly,

    dM_m/dt + d/dx[ vt (M_{m+1} + m M_{m-1}) ]
            + m vt' [ M_{m+1} + (2m-1) M_{m-1} + (m-1)(m-2) M_{m-3} ]
            - m M_{m-1} p'/(n vt) + m (vt_t/vt) [ M_m + (m-1) M_{m-2} ]  =  - m nu M_m .

(m = 3 reproduces the q equation above.)  Three consequences:

1. Source.  For m = 4 the lower-mode terms combine into an exact source for (r - r_M)/2:

       -4 T [ dq/dx + q d/dx ln(T^{3/2}/n) ]  =  -4 T (n/T^{3/2}) d/dx( T^{3/2} q / n ) .

   ChainClosure's source is -4 T dq/dx; the second piece is the commutator of d/dx with the
   local Hermite basis.  It is not small in a hot spot (q L_T^-1 ~ dq/dx).

2. Metric.  Dividing the static equations by nu(x), the streaming term becomes
   vt d/ds with s = int nu dx (collisional depth).  For Lenard-Bernstein nu does not depend
   on v, so the static kinetic equation v df/ds = d/dv[(v-u) f + T df/dv] contains nu
   ONLY through s: the dependence of the kernel on n(x) and on nu(x) is exactly a change
   of coordinate x -> s.  A kernel in physical distance (source- or field-point lam) is
   not what the kinetic equation gives.

3. Carrier speed.  In s the characteristics are an Ornstein-Uhlenbeck process
   ds/dt' = v, dv/dt' = -v + sqrt(2 T(s)) xi.  A carrier launched with speed v travels a
   depth v before it thermalizes, whatever the temperature it travels through: the range
   in s is set by the SOURCE-point thermal speed.  (In the local-basis hierarchy the same
   fact is carried by the m^2 vt' commutators, which a leading-order WKB in tau = int dx/lam
   drops.)

Result ("s src-vt + c"):

    F(x) = int W( (s(x) - s(x')) / vt(x') ) (nu(x')/vt(x')) chi(x') g(x') dx',
    g = (n/T^{3/2}) d/dx( T^{3/2} q / n ),   chi = T/nu,
    W(xi) = sum_j w_j exp(-|xi|/beta_j) / (2 beta_j),   m(kappa) = sum_j w_j/(1+beta_j^2 kappa^2),

where (w_j, beta_j) is the exact spectral decomposition of the static chain m >= 4 (the
eigenvalues of the Jacobi matrix D^-1/2 T D^-1/2) and m(kappa) = G(kappa)/kappa^2 is
ChainClosure's multiplier.  For uniform n, T every variant below is ChainClosure's F up to
the cell average of the source (a factor sinc(k dx/2)).

The integral is done cell by cell with the exact antiderivative V of W:
    F_i = sum_j [V(xi_{i,j+1/2}) - V(xi_{i,j-1/2})] chi_j g_j   (+ periodic images).

Variants (classes) differ only in metric / speed / source:
    DepthSrc      s metric, source-point vt, corrected source      <- derived form
    DepthSym      s metric, sqrt(vt_i vt_j), symmetric weights, corrected source
    TauSrc        tau = int dx/lam metric (local vt along the path), source weights, corrected
    DepthSrcNoC   DepthSrc with ChainClosure's source dq/dx       (metric effect alone)
    ChainC        ChainClosure's source-point kernel in x with the corrected source
                  (source effect alone)
"""
import os, sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from moments3 import Closure


def chain_groups(N=2000, m0=4):
    """m(kappa) = sum_j w_j/(1 + beta_j^2 kappa^2) for the static chain m >= m0."""
    ms = np.arange(m0, m0 + N)
    lam, vec = eigh_tridiagonal(np.zeros(N), 1.0/np.sqrt(ms[:-1]))
    pos = lam > 0
    return 2*vec[0][pos]**2, lam[pos]


class Kern:
    _cache = None
    def __init__(self, N=2000):
        self.w, self.b = chain_groups(N)
        self.lx = np.linspace(np.log(1e-7), np.log(80.0), 3000)
        self.Vt = 0.5*np.array([(self.w*(-np.expm1(-x/self.b))).sum() for x in np.exp(self.lx)])
    @classmethod
    def get(cls):
        if cls._cache is None:
            cls._cache = cls()
        return cls._cache
    def m(self, kap):
        kap = np.asarray(kap, float)
        return (self.w/(1 + (self.b*kap[..., None])**2)).sum(-1)
    def V(self, xi):
        a = np.abs(xi)
        v = np.interp(np.log(np.maximum(a, 1e-300)), self.lx, self.Vt, left=0.0, right=0.5)
        v = np.where(a < 1e-7, 0.5*a/1e-7*self.Vt[0]*2, v)
        return np.sign(xi)*v


def depth(w, dx):
    c = np.cumsum(w*dx); lo = c - w*dx
    return lo + 0.5*w*dx, lo, c, c[-1]


def dV(K, ci, lo, hi, tot, scale):
    """D[i, j] = int over source cell j (and its periodic images) of W(xi) dxi,
    xi = (c' - c_i)/scale[i, j]."""
    N = len(ci)
    scale = np.broadcast_to(scale, (N, N))
    nimg = int(min(np.ceil(40*scale.max()/tot), 400)) + 1
    D = np.zeros((N, N))
    for n in range(-nimg, nimg + 1):
        D += K.V((hi[None, :] + n*tot - ci[:, None])/scale) - K.V((lo[None, :] + n*tot - ci[:, None])/scale)
    return D


class _Base(Closure):
    n_aux = 1
    metric, speed, corrected = "s", "src", True
    def setup(self, g, s):
        self.K = Kern.get()
        tab = np.logspace(-4, 4, 400)
        self.logtab, self.mtab = np.log(tab), self.K.m(tab)
        self.phase = np.exp(-1j*np.outer(g.x, g.k)); self.kabs = np.abs(g.k)
    def init_aux(self, g, s):
        return np.zeros((1, g.Nx))
    def heat_flux(self, g, s, aux):
        return aux[0]
    def source(self, g, s, q):
        if self.corrected:
            w = s.T**1.5/s.n
            return g.ddx_spectral(w*q)/w
        return g.ddx_spectral(q)
    def flux(self, g, s, q):
        gs = self.source(g, s, q); chi = s.T/s.nu; vt = np.sqrt(s.T)
        if self.metric == "x":            # ChainClosure's operator
            kl = self.kabs[None, :]*s.lam[:, None]
            m = np.ones_like(kl); nz = kl > 0
            m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
            return np.real(np.fft.ifft((m*self.phase*(chi*gs)[:, None]).sum(0)))
        if self.metric == "tau":
            c, lo, hi, tot = depth(1/s.lam, g.dx)
            return dV(self.K, c, lo, hi, tot, 1.0) @ (chi*gs)
        c, lo, hi, tot = depth(s.nu, g.dx)
        if self.speed == "src":
            return dV(self.K, c, lo, hi, tot, vt[None, :]) @ (chi*gs)
        if self.speed == "fld":
            return vt**2*(dV(self.K, c, lo, hi, tot, vt[:, None]) @ (gs/s.nu))
        return vt*(dV(self.K, c, lo, hi, tot, np.sqrt(vt[:, None]*vt[None, :])) @ (vt*gs/s.nu))
    def aux_rhs(self, g, s, aux):
        q = aux[0]
        dF = g.ddx_spectral(self.flux(g, s, q))
        return (-g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q + dF)[None, :]
    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        Gmax = np.interp(np.log(np.maximum(kmax*s.lam, 1e-4)), self.logtab, self.mtab)*(kmax*s.lam)**2
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 0.8/np.max(s.nu*(3 + Gmax)))


class DepthSrc(_Base):
    name = "Chain q eq., depth kernel, source vt, corrected source"

class DepthSym(_Base):
    name = "Chain q eq., depth kernel, symmetric vt, corrected source"
    speed = "sym"

class DepthFld(_Base):
    name = "Chain q eq., depth kernel, field vt, corrected source"
    speed = "fld"

class TauSrc(_Base):
    name = "Chain q eq., tau kernel, corrected source"
    metric = "tau"

class DepthSrcNoC(_Base):
    name = "Chain q eq., depth kernel, source vt, source dq/dx"
    corrected = False

class ChainC(_Base):
    name = "Chain q eq., source-point x kernel, corrected source"
    metric = "x"

class ChainRef(_Base):
    name = "ChainClosure re-implemented (check)"
    metric = "x"; corrected = False
