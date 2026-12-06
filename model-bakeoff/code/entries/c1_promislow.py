"""c1_promislow.py -- Keith Promislow's quasi-steady closure, implemented from his note
"Tempest-Sprint3 Fourier's Law" (November 2026, posted in #closure_sprint).

This file is an implementation of the note's equation (13), not Keith's own code (he has
not posted code).  His results figure of 2026-12-03 is the check that the two agree.

The note takes the exact q equation, drops the fourth-moment term (r - r_M), treats n, u, T
as quasi-steady relative to q, solves the resulting linear equation for q by Laplace
transform, inverts the convective term to first order, and lets t -> infinity:

    q = -(3/2) n T dT/dx / D  +  (3/2) u d/dx(n T dT/dx) / D^2,     D = 3 nu + 4 <du/dx>     (13)

<.> is a delimiter that keeps D > 0 where the flow converges strongly:

    <y> = y        for y > -nu/4,
    <y> = -nu/2    for y < -nu/2,     smooth in between.

The note does not give the form in between.  Here it is the cubic that matches value and
slope at both ends (C^1); that choice is mine.  With it, D >= nu.

Limits: for u = 0 this is Fourier exactly, q = -(nT/(2 nu)) dT/dx = -kappa_F dT/dx, and for
nu large with u bounded it tends to Fourier.  No parameters, no auxiliary fields, nothing
fitted.
"""
import numpy as np
from moments3 import Closure


def delimiter(y, nu):
    s = np.clip((y + nu/2)/(nu/4), 0.0, 1.0)
    mid = -nu/2 + (nu/4)*(2*s**2 - s**3)
    return np.where(y > -nu/4, y, mid)


class QuasiSteady(Closure):
    name = "Quasi-steady (Promislow)"

    def _D(self, g, s):
        return 3*s.nu + 4*delimiter(g.ddx(s.u), s.nu)

    def heat_flux(self, g, s, aux):
        D = self._D(g, s)
        F = s.n*s.T*g.ddx(s.T)
        return -1.5*F/D + 1.5*s.u*g.ddx(F)/D**2

    def dt_limit(self, g, s):
        chi = 3*s.T/self._D(g, s)        # thermal diffusivity of the first term, 2 kappa/n
        return 0.3*g.dx**2/np.max(chi)
