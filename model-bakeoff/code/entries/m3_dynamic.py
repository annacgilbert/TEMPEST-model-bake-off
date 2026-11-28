"""m3_dynamic.py -- heat-flux closures with a dynamic (frequency-dependent) tail response.

Idea
----
ChainClosure evolves q (Hermite mode 3) exactly and closes mode 4 with the STATIC response
of the rest of the chain, a_4 = R_4(omega = 0, k) a_3.  The exact response is

    R_m(omega, k) = -i k sqrt(m) / (-i omega + nu m + i k sqrt(m+1) R_{m+1}(omega, k)).

Truncating this continued fraction one level deeper before setting omega = 0,

    R_4 ~ -2 i k / (-i omega + 4 nu + i k sqrt(5) R_5(0, k)),      etc.,

is a (J-3)-pole approximation of R_4 in omega that is exact at omega = 0 for every k
(so the static kappa(k) is still exact), exact as omega -> infinity to order
omega^-(2(J-3)+1), and exact as k lam -> 0.  It is realized, local in time, by carrying
Hermite moments 3..J as aux fields and closing mode J+1 statically.  No fitted parameters.

Nonlinear, non-uniform form
---------------------------
With G_m(w, T) = T^(m/2) He_m(w / sqrt(T)), w = v - u, define h_m = int G_m f dv:
h_0 = n, h_1 = h_2 = 0, h_3 = 2 q, h_4 = r - 3 p^2/n, ...  The VLB equation gives, EXACTLY
(E and the heating H drop out identically, by the momentum and temperature equations),

    d h_m/dt + d(u h_m)/dx + m h_m du/dx + d h_{m+1}/dx + d(m T h_{m-1})/dx
        - m h_{m-1} (dp/dx)/n - m (m-1) h_{m-2} (dq/dx)/n
        + (m (m-1)/2) dT/dx [h_{m-1} + (m-2) T h_{m-3}]  =  - m nu h_m.

m = 3 is the q equation of the brief.  Modes 3..J are evolved with this equation; the only
approximation is h_{J+1}, closed as in ChainClosure with the static linear response of
modes >= J+1 at each source point's own mean free path, in conservation form:

    h_{J+1} = -F,   F_hat(k) = sum_j mu_{J+1}(|k| lam_j) [chi d h_J/dx]_j exp(-i k x_j),
    mu_m(kappa) = G_m(kappa)/kappa^2,  G_m = i kappa sqrt(m) R_m(0, kappa),  chi = T/nu.

One term is dropped for m >= 5: the product m (m-1) h_{m-2} (dq/dx)/n, which is quadratic
in the departure from the local Maxwellian (it vanishes identically for m = 3, 4, so the
q and h_4 equations stay exact).  With it, the J = 5 system driven along the truth history
of train_b grows at the grid scale on the hot-spot flank from t ~ 25 and overflows at
t = 49 (independent of time step and of the derivative stencil): the term puts q into the
principal part, -10 (h_3/n) d h_3/dx, the usual loss of hyperbolicity of Grad-type systems
at finite heat flux.  Dropping it keeps every term linear in h_3..h_J with the full
nonlinear dependence on (n, u, T), which is the order to which h_{J+1} is closed anyway.
`quadratic = True` (classes Dyn5Full, Dyn6Full) restores the term.

Linear-tail variant (classes Lin5, Lin6, Lin8; Lin6 is the recommended entry)
----------------------------------------------------------------------------
The q and h_4 equations are kept exact (they contain no quadratic term).  Modes 5..J are
treated the way ChainClosure treats the whole tail, by linear theory with local
coefficients, but dynamically:

    d h_m/dt + d(u h_m)/dx + d h_{m+1}/dx + m T d h_{m-1}/dx = - m nu h_m,   5 <= m <= J,

i.e. the exact equation without the terms proportional to du/dx, dT/dx, dp/dx and without
the quadratic term.  Reason: at a hot/cold front the Hermite expansion about the cold local
Maxwellian does not converge (h_5/(n T^(5/2)) reaches ~40 in a stress run), and the
gradient-coupling terms then amplify the high modes.  With those terms the J = 5 and 6
closures fail on some runs (see the report); without them they completed every run tried,
J = 8 did not.  In a uniform linear problem the variants are identical.

J = 3 is ChainClosure itself (class Dyn3, kept as a regression check).
All aux fields start at zero (exact for a Maxwellian initial condition).
"""
import numpy as np
from moments3 import Closure


def tail_G(m0, kappa, Nterms=2000):
    """G_m0(kappa) = i kappa sqrt(m0) R_m0(omega=0, kappa), nu = v_t = 1.  Real, >= 0."""
    kappa = np.atleast_1d(np.asarray(kappa, float)); out = np.empty_like(kappa)
    for i, k in enumerate(kappa):
        R = 0.0
        for m in range(max(Nterms, 20*m0), m0 - 1, -1):
            R = -1j*k*np.sqrt(m)/(m + 1j*k*np.sqrt(m + 1)*R)
        out[i] = np.real(1j*k*np.sqrt(m0)*R)
    return out


class DynChain(Closure):
    """Hermite modes 3..J evolved exactly, mode J+1 closed with the static chain response."""
    J = 4
    quadratic = False         # keep the term quadratic in the departure from Maxwellian (m >= 5)
    linear_tail = False       # modes m >= 5 obey the linear chain with local coefficients (see LinTail)
    spectral = False          # derivative used for the exact terms (False: 2nd-order central, as ChainClosure)
    n_aux = 2
    name = "Dynamic chain"

    def setup(self, g, s):
        tab = np.logspace(-4, 4, 400)
        self.logtab, self.mtab = np.log(tab), tail_G(self.J + 1, tab)/tab**2
        self.phase = np.exp(-1j*np.outer(g.x, g.k))
        self.kabs = np.abs(g.k)
        # fastest characteristic of the retained chain: largest root of He_{J+1}
        self.cmax = float(np.max(np.polynomial.hermite_e.hermeroots([0]*(self.J + 1) + [1])))

    def init_aux(self, g, s):
        return np.zeros((self.n_aux, g.Nx))

    def heat_flux(self, g, s, aux):
        return 0.5*aux[0]

    def _top(self, g, s, hJ):
        """h_{J+1} = -F from the static tail response with local mean free path."""
        chi = s.T/s.nu
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        Fh = (m*self.phase*(chi*g.ddx_spectral(hJ))[:, None]).sum(0)
        return -Fh                                                        # Fourier coefficients of h_{J+1}

    def aux_rhs(self, g, s, aux):
        J = self.J
        d = g.ddx_spectral if self.spectral else g.ddx
        zero = np.zeros(g.Nx)
        h = {0: s.n, 1: zero, 2: zero}
        for i in range(aux.shape[0]):
            h[3 + i] = aux[i]
        ux, Tx, pxn = d(s.u), d(s.T), d(s.p)/s.n
        qxn = d(0.5*h[3])/s.n
        dtop = np.real(np.fft.ifft(1j*g.k*self._top(g, s, h[J])))         # d h_{J+1}/dx
        out = np.empty_like(aux)
        for m in range(3, J + 1):
            up = dtop if m == J else d(h[m + 1])
            if self.linear_tail and m >= 5:
                # tail mode: linear chain with local coefficients, advected conservatively
                out[m - 3] = -(d(s.u*h[m]) + up + m*s.T*d(h[m - 1])) - m*s.nu*h[m]
                continue
            out[m - 3] = -(d(s.u*h[m]) + m*h[m]*ux + up + d(m*s.T*h[m - 1])
                           - m*h[m - 1]*pxn - (m*(m - 1)*h[m - 2]*qxn if self.quadratic else 0.0)
                           + 0.5*m*(m - 1)*Tx*(h[m - 1] + (m - 2)*s.T*h[m - 3])) - m*s.nu*h[m]
        return out

    def dt_limit(self, g, s):
        kmax = np.pi/g.dx
        kl = np.maximum(kmax*s.lam, 1e-4)
        Gmax = np.interp(np.log(kl), self.logtab, self.mtab)*kl**2
        return min(0.4*g.dx/np.max(abs(s.u) + self.cmax*np.sqrt(s.T)), 0.8/np.max(s.nu*(self.J + Gmax)))


class Dyn3(DynChain):
    J = 3; n_aux = 1; name = "Dynamic chain J=3 (= ChainClosure)"

class Dyn4(DynChain):
    J = 4; n_aux = 2; name = "Dynamic chain J=4"

class Dyn5(DynChain):
    J = 5; n_aux = 3; name = "Dynamic chain J=5"

class Dyn6(DynChain):
    J = 6; n_aux = 4; name = "Dynamic chain J=6"

class Dyn8(DynChain):
    J = 8; n_aux = 6; name = "Dynamic chain J=8"

class Dyn5Full(Dyn5):
    quadratic = True; name = "Dynamic chain J=5, quadratic term kept"

class Dyn6Full(Dyn6):
    quadratic = True; name = "Dynamic chain J=6, quadratic term kept"

class Lin5(Dyn5):
    linear_tail = True; name = "Dynamic chain J=5, linear tail"

class Lin6(Dyn6):
    linear_tail = True; name = "Dynamic chain J=6, linear tail"

class Lin8(Dyn8):
    linear_tail = True; name = "Dynamic chain J=8, linear tail"
