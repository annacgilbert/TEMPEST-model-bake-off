"""
moments3.py -- the 3-moment (n, u, p) solver for the TEMPEST closure sprint.

These are the EXACT first three moment equations of the 1D1V VLB model in vlb.py
(same units, same E, same nu).  The only unknown is the heat flux q, which the
entrant's closure supplies:

    dn/dt + d(n u)/dx                         = 0
    d(n u)/dt + d(n u^2 + p)/dx               = -n E
    dW/dt + d((W + p) u + q)/dx               = -n u E ,   W = n u^2/2 + p/2
    dE/dx = 1 - n   (field="poisson")   or   E = 0   (field="none")

Collision terms vanish identically from these three equations (the Dougherty
operator conserves n, nu, energy), so no collisional closure appears here; nu only
enters through the closure itself.  With one velocity dimension there is no
traceless stress and p = nT exactly, so q is the ONLY closure.

Numerics: finite volume, periodic, MUSCL (MC limiter) + Rusanov flux with gamma = 3,
q differenced centrally, SSP-RK3, dt from CFL, plasma period and the closure.
"""
import numpy as np
from types import SimpleNamespace


class Grid:
    def __init__(self, L, Nx, nu0, nu_model="const", field="poisson"):
        self.L, self.Nx, self.dx = L, Nx, L/Nx
        self.x = (np.arange(Nx))*self.dx          # same nodes as vlb.VLB
        self.k = 2*np.pi*np.fft.fftfreq(Nx, d=self.dx)
        self.nu0, self.nu_model, self.field = nu0, nu_model, field

    def nu(self, n, T):
        if self.nu_model == "const":
            return self.nu0*np.ones_like(n)
        return self.nu0*n*np.maximum(T, 1e-8)**-1.5

    def ddx(self, f):
        """Second-order central derivative, periodic."""
        return (np.roll(f, -1) - np.roll(f, 1))/(2*self.dx)

    def ddx_spectral(self, f):
        return np.real(np.fft.ifft(1j*self.k*np.fft.fft(f)))

    def efield(self, n):
        if self.field == "none":
            return np.zeros_like(n)
        rh = np.fft.fft(1.0 - n); Eh = np.zeros_like(rh); nz = self.k != 0
        Eh[nz] = rh[nz]/(1j*self.k[nz])
        return np.real(np.fft.ifft(Eh))

    def state(self, n, u, p, t=0.0):
        T = p/n
        nu = self.nu(n, T)
        return SimpleNamespace(n=n, u=u, p=p, T=T, nu=nu, lam=np.sqrt(T)/nu,
                               kappaF=n*T/(2*nu), E=self.efield(n), t=t)


class Closure:
    """Base class.  An entry subclasses this and implements heat_flux().

    heat_flux(grid, s, aux) -> q at the Nx cell centres.
        s has fields n, u, p, T, nu, lam (= sqrt(T)/nu), kappaF (= nT/(2 nu)), E, t.
    Optional, for closures with their own evolving fields (memory, extra moments):
        n_aux, init_aux(grid, s) -> (n_aux, Nx),  aux_rhs(grid, s, aux) -> d aux/dt
    Optional: dt_limit(grid, s) -> largest stable time step for this closure.
    """
    name = "base"
    n_aux = 0
    def setup(self, grid, s): pass
    def init_aux(self, grid, s): return np.zeros((self.n_aux, grid.Nx))
    def heat_flux(self, grid, s, aux): raise NotImplementedError
    def aux_rhs(self, grid, s, aux): return np.zeros_like(aux)
    def dt_limit(self, grid, s): return np.inf


def _limiter(a, b):
    """Monotonized-central (MC) limiter: TVD, and far less diffusive than minmod for the
    thermal (contact-like) mode, whose physical diffusivity can be below Rusanov's a*dx/2."""
    return np.where(a*b > 0, np.sign(a)*np.minimum(np.minimum(2*abs(a), 2*abs(b)), 0.5*abs(a + b)), 0.0)


class Moments3:
    def __init__(self, grid, closure, cfl=0.4, dt_plasma=0.2, heating=None):
        self.g, self.c = grid, closure
        self.heating = heating          # same callable (x, t) -> H(x) as vlb.VLB; energy source n H
        self.cfl, self.dt_plasma = cfl, dt_plasma
        self.t = 0.0

    def set_state(self, n, u, T):
        g = self.g
        n, u, T = [np.broadcast_to(np.asarray(a, float), (g.Nx,)).copy() for a in (n, u, T)]
        p = n*T
        self.U = np.array([n, n*u, 0.5*n*u**2 + 0.5*p])
        s = g.state(n, u, p, self.t)
        self.c.setup(g, s)
        self.aux = self.c.init_aux(g, s)

    def prim(self, U):
        n = U[0]; u = U[1]/n; p = 2*U[2] - n*u**2
        return n, u, p

    def rhs(self, U, aux, t):
        g = self.g
        n, u, p = self.prim(U)
        s = g.state(n, u, p, t)
        q = self.c.heat_flux(g, s, aux)
        # MUSCL reconstruction of primitives at face i+1/2 (left = cell i, right = cell i+1)
        W = np.array([n, u, p])
        dW = _limiter(W - np.roll(W, 1, axis=1), np.roll(W, -1, axis=1) - W)
        WL = W + 0.5*dW
        WR = np.roll(W - 0.5*dW, -1, axis=1)
        def flux(Wf):
            nf, uf, pf = Wf
            Ef = 0.5*nf*uf**2 + 0.5*pf
            return np.array([nf*uf, nf*uf**2 + pf, (Ef + pf)*uf]), np.array([nf, nf*uf, Ef])
        FL, UL = flux(WL); FR, UR = flux(WR)
        a = np.maximum(abs(WL[1]) + np.sqrt(3*WL[2]/WL[0]), abs(WR[1]) + np.sqrt(3*WR[2]/WR[0]))
        F = 0.5*(FL + FR) - 0.5*a*(UR - UL)
        F[2] += 0.5*(q + np.roll(q, -1))           # heat flux at faces
        dU = -(F - np.roll(F, 1, axis=1))/g.dx
        dU[1] += -n*s.E
        dU[2] += -n*u*s.E
        if self.heating is not None:
            dU[2] += n*self.heating(g.x, t)
        return dU, self.c.aux_rhs(g, s, aux), s, q

    def dt_max(self):
        g = self.g
        n, u, p = self.prim(self.U)
        s = g.state(n, u, p, self.t)
        dt = self.cfl*g.dx/np.max(abs(u) + np.sqrt(3*p/n))
        if g.field == "poisson":
            dt = min(dt, self.dt_plasma)
        return min(dt, self.c.dt_limit(g, s))

    def step(self, dt):
        U0, A0, t0 = self.U, self.aux, self.t
        k1, a1, _, _ = self.rhs(U0, A0, t0)
        U1 = U0 + dt*k1; A1 = A0 + dt*a1
        k2, a2, _, _ = self.rhs(U1, A1, t0 + dt)
        U2 = 0.75*U0 + 0.25*(U1 + dt*k2); A2 = 0.75*A0 + 0.25*(A1 + dt*a2)
        k3, a3, _, _ = self.rhs(U2, A2, t0 + 0.5*dt)
        self.U = U0/3 + 2/3*(U2 + dt*k3); self.aux = A0/3 + 2/3*(A2 + dt*a3)
        self.t = t0 + dt

    def snapshot(self):
        n, u, p = self.prim(self.U)
        _, _, s, q = self.rhs(self.U, self.aux, self.t)
        return dict(t=self.t, n=n.copy(), u=u.copy(), p=p.copy(), T=p/n, q=q.copy(), E=s.E.copy())

    def run(self, t_end, out_times=None):
        out_times = list(out_times) if out_times is not None else [t_end]
        snaps = [self.snapshot()]
        for to in out_times:
            while self.t < to - 1e-12:
                self.step(min(self.dt_max(), to - self.t))
            snaps.append(self.snapshot())
        return snaps


def a_priori(closure, grid, snap, aux=None):
    """Tier-0 evaluation: the closure's q on a ground-truth snapshot's own (n, u, T)."""
    s = grid.state(snap["n"], snap["u"], snap["n"]*snap["T"], snap.get("t", 0.0))
    closure.setup(grid, s)
    if aux is None:
        aux = closure.init_aux(grid, s)
    return closure.heat_flux(grid, s, aux)
