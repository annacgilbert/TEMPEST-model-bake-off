"""p1_pinn.py -- physics-informed local neural closure for the heat flux (agent p1_pinn).

q is evolved with its exact equation; the single unclosed term (1/2) d(r - r_M)/dx is
replaced by a local network model in a form that cannot pump q:

    dq/dt = -d(u q)/dx - 3 q du/dx - (3/2) p dT/dx - 3 nu q
            + d/dx[ chi g dq/dx (+ p T f) ] - nu h q,          chi = T/nu,   g, h >= 0.

g, h (and optionally f) are outputs of a small tanh MLP of local dimensionless features,
symmetrised under x -> -x.  As lam/L -> 0 the added terms are O((lam/L)^2) relative to the
drive, so q -> -kappa_F dT/dx (Fourier).  Trained by p1_pinn_train.py (PDE-residual loss on
truth histories of train_* cases).  No Hermite-chain response function is used.
"""
import os
import numpy as np
from moments3 import Closure

HERE = os.path.dirname(os.path.abspath(__file__))
NFEAT = 7
PARITY = np.array([-1.0, -1.0, 1.0, -1.0, 1.0, 1.0, 1.0])
SCALE = np.array([5.0, 1.0, 2.0, 1.0, 2.0, 1.0, 1.0])


def features(n, u, T, q, nu, dx):
    """Local dimensionless inputs, compressed with asinh.  lam = sqrt(T)/nu.
      0  a  = q/(p v_t)                 (odd under x -> -x)
      1  b  = lam dlnT/dx               (odd; local Knudsen number)
      2  c  = lam (dq/dx)/(p v_t)       (even)
      3  e  = lam dln n/dx              (odd)
      4  w  = lam (du/dx)/v_t           (even)
      5  d2 = lam^2 (d2T/dx2)/T         (even)
      6  kq = lam * k_loc,  k_loc^2 = |q_xx^2 - q_x q_xxx| / |q_x^2 - q q_xx|   (even)
         (Teager-Kaiser local wavenumber of q: equals k for a single Fourier mode at any
          amplitude, so it is the only input that survives in the linear limit)
    """
    ddx = lambda f: (np.roll(f, -1, -1) - np.roll(f, 1, -1))/(2*dx)
    vt = np.sqrt(T); lam = vt/nu; p = n*T
    d2T = (np.roll(T, -1, -1) - 2*T + np.roll(T, 1, -1))/dx**2
    q1 = ddx(q); q2 = (np.roll(q, -1, -1) - 2*q + np.roll(q, 1, -1))/dx**2
    q3 = (np.roll(q2, -1, -1) - np.roll(q2, 1, -1))/(2*dx)
    kq = lam*np.sqrt(np.abs(q2*q2 - q1*q3)/(np.abs(q1*q1 - q*q2) + 1e-300))
    f = np.stack([q/(p*vt), lam*ddx(T)/T, lam*q1/(p*vt), lam*ddx(n)/n, lam*ddx(u)/vt, lam**2*d2T/T, kq], -1)
    return np.arcsinh(SCALE*f)


def mlp_forward(X, Ws, bs, parity):
    out = 0
    for Xi in (X, X*parity):
        a = Xi
        for l, (W, b) in enumerate(zip(Ws, bs)):
            a = a @ W + b
            if l < len(Ws) - 1: a = np.tanh(a)
        out = out + 0.5*a
    return out


def _softplus(x):
    return np.logaddexp(0.0, x)


def heads_from_raw(r, heads, pin, X=None, deriv=False):
    """raw outputs -> (g, h, f).  pin=1: g = 1/(1 + softplus(raw)*s), h = softplus(raw)*s, f = raw*s,
    with s = |X|^2/(1+|X|^2), so that g -> 1, h, f -> 0 in the collisional limit."""
    j = 0; z = np.zeros(r.shape[:-1]); g = h = f = z; dg = dh = df = z
    sig = lambda x: 0.5*(1 + np.tanh(0.5*x))
    if pin:
        s2 = np.sum(X**2, -1); s = s2/(1 + s2)
    if "g" in heads:
        x = r[..., j]; j += 1
        if pin: g = 1/(1 + _softplus(x)*s); dg = -g*g*sig(x)*s
        else:   g = _softplus(x); dg = sig(x)
    if "h" in heads:
        x = r[..., j]; j += 1
        h = _softplus(x); dh = sig(x)
        if pin: h = h*s; dh = dh*s
    if "f" in heads:
        x = r[..., j]; j += 1
        f = x; df = np.ones_like(x)
        if pin: f = f*s; df = s
    return (g, h, f, dg, dh, df) if deriv else (g, h, f)


class PinnClosure(Closure):
    """Subclasses set WEIGHTS (npz next to this file)."""
    name = "PINN local closure"
    WEIGHTS = "p1_pinn_weights.npz"
    n_aux = 1
    GSCALE = 1.0
    def __init__(self):
        w = np.load(os.path.join(HERE, self.WEIGHTS))
        nl = sum(1 for k in w.files if k.startswith("W"))
        self.Ws = [w[f"W{i}"] for i in range(nl)]; self.bs = [w[f"b{i}"] for i in range(nl)]
        self.heads, self.pin, self.sel = str(w["heads"]), int(w["pin"]), w["sel"]
    def init_aux(self, g, s):
        return np.zeros((1, g.Nx))
    def heat_flux(self, g, s, aux):
        return aux[0]
    def _net(self, g, s, q):
        X = features(s.n, s.u, s.T, q, s.nu, g.dx)[:, self.sel]
        raw = mlp_forward(X, self.Ws, self.bs, PARITY[self.sel])
        gg, h, f = heads_from_raw(raw, self.heads, self.pin, X)
        return self.GSCALE*gg, h, f
    def aux_rhs(self, g, s, aux):
        q = aux[0]
        gg, h, f = self._net(g, s, q)
        D = s.T/s.nu*gg; Df = 0.5*(D + np.roll(D, -1))
        pTf = s.p*s.T*f
        Fh = Df*(np.roll(q, -1) - q)/g.dx + 0.5*(pTf + np.roll(pTf, -1))
        self._Dmax = float(np.max(Df)); self._hmax = float(np.max(s.nu*(3 + h)))
        return (-g.ddx(s.u*q) - 3*q*g.ddx(s.u) - 1.5*s.p*g.ddx(s.T) - 3*s.nu*q - s.nu*h*q
                + (Fh - np.roll(Fh, 1))/g.dx)[None, :]
    def dt_limit(self, g, s):
        # explicit RK3: needs dt*(4 D/dx^2 + nu(3+h)) < ~2.5.  D from the last rhs call, with margin.
        Dmax = getattr(self, "_Dmax", None)
        if Dmax is None:
            Dmax = float(np.max(s.T/s.nu))*2.0; hmax = float(np.max(3*s.nu))
        else:
            Dmax, hmax = 1.5*Dmax, self._hmax
        return min(0.4*g.dx/np.max(abs(s.u) + 3*np.sqrt(s.T)), 1.2/(4*Dmax/g.dx**2 + hmax))


class PinnDiffusive(PinnClosure):
    """Diffusivity head only (g >= 0, pinned to 1 in the collisional limit): cannot pump q."""
    name = "PINN local closure (diffusive only)"
    WEIGHTS = "p1_pinn_weights_g.npz"
