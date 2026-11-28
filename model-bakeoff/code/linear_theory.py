"""
Exact linear theory for 1D1V Vlasov--Lenard--Bernstein (Dougherty) + Poisson,
about a uniform Maxwellian (n=1, u=0, T=1), immobile uniform ions.

Units: t in 1/omega_p, x in lambda_D, v in v_t=sqrt(T0/m), n in n0, T in T0.

Asymmetric Hermite expansion f = sum_m c_m He_m(v) F_M(v).  With the symmetric
scaling a_m = sqrt(m!) c_m, the linearized system for a Fourier mode k is

  d a_m/dt = -i k ( sqrt(m) a_{m-1} + sqrt(m+1) a_{m+1} )  - nu m a_m  (m>=3)
  modes 0,1,2 are undamped (conservation), mode 1 also gets -E with i k E = -a_0.

Moments: dn = a_0, du = a_1, dT = sqrt(2) a_2, q = 3 c_3 = (3/sqrt(6)) a_3.
"""
import numpy as np
from scipy.linalg import expm

def hermite_matrix(k, nu, N=400, poisson=True):
    A = np.zeros((N, N), dtype=complex)
    for m in range(N):
        if m > 0:
            A[m, m-1] += -1j*k*np.sqrt(m)
        if m < N-1:
            A[m, m+1] += -1j*k*np.sqrt(m+1)
        if m >= 3:
            A[m, m] += -nu*m
    if poisson:
        # electrons: dt a_1 += -E ;  i k E = -a_0  ->  E = i a_0 / k
        A[1, 0] += -1j/k
    return A

def linear_history(k, nu, eps, times, N=400, poisson=True):
    """Initial condition: Maxwellian with T = 1 + eps cos(kx), n = 1.
    Returns complex Fourier amplitudes (cos-mode) of dT and q vs time."""
    A = hermite_matrix(k, nu, N, poisson)
    a0 = np.zeros(N, dtype=complex)
    a0[2] = eps/np.sqrt(2.0)
    dT, q = [], []
    dt = times[1]-times[0]
    P = expm(A*dt)
    a = a0.copy()
    for _ in times:
        dT.append(np.sqrt(2.0)*a[2]); q.append(3.0/np.sqrt(6.0)*a[3])
        a = P @ a
    return np.array(dT), np.array(q)

def kappa_static(klam, Nterms=2000):
    """Static linear heat-flux response kappa(k)/kappa_F for constant nu,
    q_hat = -i k kappa(k) T_hat, kappa_F = n T/(2 nu).  klam = k*lambda_mfp, lambda=v_t/nu.
    Continued fraction R_m = a_m/a_{m-1} = -i k sqrt(m) / (nu m + i k sqrt(m+1) R_{m+1})."""
    klam = np.atleast_1d(np.asarray(klam, float))
    out = np.empty_like(klam)
    for i, kl in enumerate(klam):
        nu, k = 1.0, kl
        R = 0.0
        for m in range(Nterms, 2, -1):
            R = -1j*k*np.sqrt(m)/(nu*m + 1j*k*np.sqrt(m+1)*R)
        # q = (sqrt(3)/2) R_3 dT ; kappa/kappa_F = i sqrt(3) nu R_3 / k
        out[i] = np.real(1j*np.sqrt(3.0)*nu*R/k)
    return out

if __name__ == "__main__":
    for kl in [1e-3, 0.01, 0.1, 0.3, 1, 3, 10]:
        print(kl, kappa_static(kl)[0])
