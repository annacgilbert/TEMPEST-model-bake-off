"""entries/m4_referee.py -- referee's corrected variants of my_closures.ChainClosure.

Finding: ChainClosure closes r - r_M with the LINEAR chain response about a uniform
Maxwellian, (1/2)(r - r_M) = -K[chi dq/dx].  The exact equation for D = r - r_M (fourth
central moment of the VLB equation, heating and E cancel) is

    D_t D + 5 D du/dx + d(M5)/dx - 12 T dq/dx - 8 q (dp/dx)/n = -4 nu D,   M5 = 20 T q + (c_5 part),

so at the same (second) order in Knudsen number, in a non-uniform plasma,

    (1/2)(r - r_M) = -(1/nu) [ T dq/dx + (3/2) q dT/dx - q T d(ln n)/dx ].

ChainClosure keeps only the first term.  The two classes below put the missing terms inside
the same source-point chain kernel (no fitted parameters):

    ChainQTx      adds (3/2)(q/nu) dT/dx
    ChainBurnett  adds (3/2)(q/nu) dT/dx - (q T/nu) d(ln n)/dx     (the full second-order source)

Uniform-plasma linear response (Tier 1) is unchanged: the added terms are quadratic.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from my_closures import ChainClosure


class ChainQTx(ChainClosure):
    name = "Chain + (3/2) q dT/dx source"
    density_term = False
    def _flux(self, g, s, q):
        src = s.T/s.nu*g.ddx_spectral(q) + 1.5*q/s.nu*g.ddx_spectral(s.T)
        if self.density_term:
            src = src - q*s.T/s.nu*g.ddx_spectral(np.log(s.n))
        kl = self.kabs[None, :]*s.lam[:, None]
        m = np.ones_like(kl); nz = kl > 0
        m[nz] = np.interp(np.log(kl[nz]), self.logtab, self.mtab)
        return (m*self.phase*src[:, None]).sum(0)


class ChainBurnett(ChainQTx):
    name = "Chain + full second-order source"
    density_term = True
