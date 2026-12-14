"""Linear Kramers-Kronig test (Voigt series, as in Boukamp 1995 and Schoenleber et al. 2014).

Z_KK = R0 + 1/(j w C) + sum_k Rk / (1 + j w tau_k), tau_k log-spaced over the band; R0, 1/C and Rk by linear least
squares on (Z_KK - Z)/|Z| (real and imaginary parts). Anything a KK-consistent (linear, causal, stable) system can
produce is absorbed, so the residual estimates measurement noise plus drift during the sweep.
sigma = sqrt(sum |r|^2 / (N - p/2)): total standard deviation of one complex reading, relative to |Z|
(N complex points, p real coefficients)."""
import numpy as np


def kk_sigma(omega, Z, m=8):
    tau = np.logspace(np.log10(1 / omega.max()), np.log10(1 / omega.min()), m)
    cols = [np.ones_like(omega, complex), 1 / (1j * omega)] + [1 / (1 + 1j * omega * t) for t in tau]
    A = np.array(cols).T / np.abs(Z)[:, None]
    b = Z / np.abs(Z)
    Ar = np.vstack([A.real, A.imag]); br = np.r_[b.real, b.imag]
    x, *_ = np.linalg.lstsq(Ar, br, rcond=None)
    r = (A @ x - b)
    return float(np.sqrt(np.sum(np.abs(r) ** 2) / (len(Z) - Ar.shape[1] / 2)))
