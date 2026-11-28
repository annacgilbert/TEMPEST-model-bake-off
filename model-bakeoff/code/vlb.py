"""
vlb.py -- ground truth for the TEMPEST heat-flux closure sprint.

Solves the 1D1V Vlasov--Lenard--Bernstein (Dougherty) equation for electrons
on an immobile, uniform, neutralizing ion background, periodic in x:

    df/dt + v df/dx - E df/dv = nu(x) d/dv[ (v-u) f + T df/dv ] + H(x,t) d^2f/dv^2
    dE/dx = 1 - n                       (Poisson; field="poisson")
    E = 0                               (field="none": neutral-gas track)

Units: t in 1/omega_p, x in lambda_D, v in v_t0 = sqrt(T0/m), n in n0, T in T0,
E in m v_t0 omega_p / e.  u, T are the local moments of f, so the collision
operator conserves n, nu and energy exactly (discretely as well, see below).

Collision-frequency models:
    "const"    nu = nu0
    "coulomb"  nu = nu0 * n * T**(-3/2)   (gives kappa_F = T^{5/2}/(2 nu0), Spitzer-like)

Numerics (second-order Strang splitting):
    C(dt/2) X(dt/2) V(dt) X(dt/2) C(dt/2)
    X : exact spectral shift in x (periodic)
    V : exact spectral shift in v by E dt (f ~ 0 at |v| = vmax), E from spectral Poisson
    C : TR-BDF2 (L-stable, 2nd order) on a conservative central discretization of the
        Dougherty flux, u, T taken from f at the start of the sub-step.  For this
        discretization each implicit stage conserves n, nu and energy exactly (the fixed
        point is u^{n+1}=u^n, T^{n+1}=T^n); with heating H energy rises by the heating.
"""
import numpy as np


class VLB:
    def __init__(self, L, Nx, Nv, vmax, nu0, nu_model="const", field="poisson",
                 heating=None):
        self.L, self.Nx, self.Nv, self.vmax = L, Nx, Nv, vmax
        self.nu0, self.nu_model, self.field = nu0, nu_model, field
        self.heating = heating                 # callable (x, t) -> H(x) >= 0, or None
        self.dx = L/Nx
        self.x = np.arange(Nx)*self.dx
        self.dv = 2*vmax/Nv
        self.v = -vmax + (np.arange(Nv)+0.5)*self.dv
        self.kx = 2*np.pi*np.fft.fftfreq(Nx, d=self.dx)
        self.kv = 2*np.pi*np.fft.fftfreq(Nv, d=self.dv)
        self.t = 0.0
        self.f = None

    # ---------------- initial conditions ----------------
    def set_maxwellian(self, n, u, T):
        n, u, T = [np.broadcast_to(np.asarray(a, float), (self.Nx,)) for a in (n, u, T)]
        V = self.v[None, :]
        self.f = n[:, None]/np.sqrt(2*np.pi*T[:, None])*np.exp(-(V-u[:, None])**2/(2*T[:, None]))
        # renormalize so discrete moments equal the requested ones exactly
        m = self.moments()
        self.f *= (n/m["n"])[:, None]

    # ---------------- moments ----------------
    def moments(self, f=None):
        f = self.f if f is None else f
        v, dv = self.v[None, :], self.dv
        n = f.sum(1)*dv
        u = (f*v).sum(1)*dv/n
        w = v - u[:, None]
        p = (f*w**2).sum(1)*dv
        T = p/n
        q = 0.5*(f*w**3).sum(1)*dv
        r = (f*w**4).sum(1)*dv
        return dict(n=n, u=u, p=p, T=T, q=q, r=r)

    def efield(self, n):
        if self.field == "none":
            return np.zeros_like(n)
        rho_hat = np.fft.fft(1.0 - n)
        E_hat = np.zeros_like(rho_hat)
        nz = self.kx != 0
        E_hat[nz] = rho_hat[nz]/(1j*self.kx[nz])
        return np.real(np.fft.ifft(E_hat))

    def nu(self, n, T):
        if self.nu_model == "const":
            return self.nu0*np.ones_like(n)
        if self.nu_model == "coulomb":
            return self.nu0*n*np.maximum(T, 1e-8)**-1.5
        raise ValueError(self.nu_model)

    def energy(self):
        ke = 0.5*(self.f*self.v[None, :]**2).sum()*self.dv*self.dx
        E = self.efield(self.moments()["n"])
        return ke, 0.5*(E**2).sum()*self.dx

    # ---------------- split operators ----------------
    def _x_shift(self, tau):
        fh = np.fft.fft(self.f, axis=0)
        fh *= np.exp(-1j*self.kx[:, None]*self.v[None, :]*tau)
        self.f = np.real(np.fft.ifft(fh, axis=0))

    def _v_shift(self, tau):
        n = self.f.sum(1)*self.dv
        E = self.efield(n)
        if not np.any(E):
            return
        fh = np.fft.fft(self.f, axis=1)
        fh *= np.exp(1j*self.kv[None, :]*E[:, None]*tau)   # f(v) <- f(v + E tau)
        self.f = np.real(np.fft.ifft(fh, axis=1))

    def _collide(self, tau):
        m = self.moments()
        nu = self.nu(m["n"], m["T"])
        H = np.zeros(self.Nx) if self.heating is None else self.heating(self.x, self.t)
        A = nu                       # drift coefficient
        B = nu*m["T"] + H            # diffusion coefficient
        u = m["u"]
        dv, v, Nv = self.dv, self.v, self.Nv
        # face flux F_{j+1/2} = A[((v_j-u) f_j + (v_{j+1}-u) f_{j+1})/2] + B (f_{j+1}-f_j)/dv
        # D f_j = (F_{j+1/2} - F_{j-1/2})/dv, zero flux at the ends
        W = v[None, :] - u[:, None]                     # (Nx, Nv)
        a = (A[:, None]*W[:, :-1]/2 - B[:, None]/dv)    # coeff of f_j   in F_{j+1/2}
        b = (A[:, None]*W[:, 1:]/2 + B[:, None]/dv)     # coeff of f_j+1 in F_{j+1/2}
        lower = np.zeros((self.Nx, Nv)); diag = np.zeros((self.Nx, Nv)); upper = np.zeros((self.Nx, Nv))
        # contribution +F_{j+1/2}/dv to row j, -F_{j-1/2}/dv to row j+1
        diag[:, :-1] += a/dv;   upper[:, :-1] += b/dv
        diag[:, 1:] -= b/dv;    lower[:, 1:] -= a/dv
        # TR-BDF2 (L-stable, 2nd order).  u, T (and nu) are exact invariants of this
        # sub-step, so freezing them at the start is exact (with heating H it is O(tau^2)).
        g = 2.0 - np.sqrt(2.0)
        f0 = self.f
        rhs = f0 + 0.5*g*tau*_tridot(lower, diag, upper, f0)
        c = 0.5*g*tau
        fg = _thomas(-c*lower, 1.0 - c*diag, -c*upper, rhs)
        c = (1.0 - g)/(2.0 - g)*tau
        rhs = fg/(g*(2.0 - g)) - (1.0 - g)**2/(g*(2.0 - g))*f0
        self.f = _thomas(-c*lower, 1.0 - c*diag, -c*upper, rhs)

    def step(self, dt):
        self._collide(dt/2)
        self._x_shift(dt/2)
        self._v_shift(dt)
        self._x_shift(dt/2)
        self._collide(dt/2)
        self.t += dt


def _tridot(a, b, c, x):
    y = b*x
    y[:, 1:] += a[:, 1:]*x[:, :-1]
    y[:, :-1] += c[:, :-1]*x[:, 1:]
    return y


def _thomas(a, b, c, d):
    """Batched tridiagonal solve along axis 1. a: sub (a[:,0] unused), b: diag, c: super."""
    n = b.shape[1]
    cp = np.empty_like(b); dp = np.empty_like(d)
    cp[:, 0] = c[:, 0]/b[:, 0]; dp[:, 0] = d[:, 0]/b[:, 0]
    for i in range(1, n):
        den = b[:, i] - a[:, i]*cp[:, i-1]
        cp[:, i] = c[:, i]/den
        dp[:, i] = (d[:, i] - a[:, i]*dp[:, i-1])/den
    x = np.empty_like(d)
    x[:, -1] = dp[:, -1]
    for i in range(n-2, -1, -1):
        x[:, i] = dp[:, i] - cp[:, i]*x[:, i+1]
    return x


def run(sim, t_end, dt, every=None, callback=None):
    """Advance to t_end, returning a list of snapshot dicts (t + moments + E)."""
    snaps = []
    nsteps = int(round(t_end/dt))
    every = every or max(1, nsteps//100)
    def snap():
        m = sim.moments(); m["E"] = sim.efield(m["n"]); m["t"] = sim.t
        snaps.append({k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in m.items()})
        if callback: callback(sim)
    snap()
    for i in range(1, nsteps+1):
        sim.step(dt)
        if i % every == 0:
            snap()
    return snaps
