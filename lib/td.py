"""Voltage response of the six-parameter circuit to a 1 A current step from rest: inverse Laplace transform of
Z(s)/s by the fixed Talbot method (24 nodes). step(t, p) in volts per ampere."""
import numpy as np
M = 24; k = np.arange(1, M); th = k * np.pi / M; cot = 1 / np.tan(th); sig = th + (th * cot - 1) * cot
def Z(s, p):
    Rs, R1, Q1, g1, Q2, g2 = p
    return Rs + R1 / (1 + R1 * Q1 * s ** (1 - g1)) + 1 / (Q2 * s ** (1 - g2))
def step(t, p):
    t = np.atleast_1d(np.asarray(t, float)); tt = t[:, None]; r = 2 * M / (5 * tt); S = r * th * (cot + 1j)
    F = lambda s: Z(s, p) / s
    return (r / M * (0.5 * np.real(F(r + 0j) * np.exp(r * tt)) + np.sum(np.real(np.exp(tt * S) * F(S) * (1 + 1j * sig)), 1, keepdims=True)))[:, 0]
