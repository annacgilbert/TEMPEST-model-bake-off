"""closures_extra.py -- baselines added for evaluate_plus.py; closures.py is unchanged."""
import numpy as np
from closures import Fourier, LinearKernel
from linear_theory import kappa_static


class FixedKernel(LinearKernel):
    """The delivered LinearKernel under a name that states its assumption."""
    name = "Linear kernel (fixed lambda)"


class LocalKernel(Fourier):
    """Linear kernel with a locally varying mean free path, taken at the source point:

        q_hat(k) = sum_j K(|k| lam_j) q_F(x_j) exp(-i k x_j),    K = kappa(k lam)/kappa_F.

    Each point's Fourier flux is spread with the exact linear VLB response at that point's
    own lam = sqrt(T)/nu.  Reduces to LinearKernel when lam is uniform, and to Fourier as
    k lam -> 0.  One way to localize the kernel, not the only one."""
    name = "Linear kernel (local lambda)"
    def setup(self, g, s):
        self.tab = np.logspace(-4, 4, 400)
        self.logtab, self.Ktab = np.log(self.tab), kappa_static(self.tab)
        self.phase = np.exp(-1j*np.outer(g.x, g.k))            # (Nx source points, Nk)
    def heat_flux(self, g, s, aux):
        qF = -s.kappaF*g.ddx(s.T)
        kl = np.abs(g.k)[None, :]*s.lam[:, None]
        K = np.ones_like(kl); nz = kl > 0
        K[nz] = np.interp(np.log(kl[nz]), self.logtab, self.Ktab)
        return np.real(np.fft.ifft((K*self.phase*qF[:, None]).sum(0)))
