"""example_entry.py -- the smallest possible entry (Fourier's law), as a template.

    python evaluate.py example_entry.py:MyClosure
"""
from moments3 import Closure


class MyClosure(Closure):
    name = "my-closure"
    def heat_flux(self, grid, s, aux):
        # s.n, s.u, s.T, s.p, s.E, s.t ; s.nu, s.lam = sqrt(T)/nu, s.kappaF = nT/(2 nu)
        return -s.kappaF*grid.ddx(s.T)
    def dt_limit(self, grid, s):
        return 0.3*grid.dx**2/(2*s.kappaF/s.n).max()
