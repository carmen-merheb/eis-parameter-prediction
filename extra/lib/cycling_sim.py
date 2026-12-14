"""The six-parameter circuit run through the +/-100 A cycling, sampled like the logger, and passed through the same
per-cycle feature code as the measured data (lib/cycle_features.py = Checkpoint 1 src/features.py, unchanged).

Periodic steady state of a symmetric square wave (charge +I for Th, discharge -I for Th):
  v(t) = Rs*i(t) + sum over odd k of (4I / (pi k)) * Im[Z'(j k w0) exp(j k w0 t)],   w0 = pi / Th,
where Z' is the circuit without Rs (the series resistance is applied exactly, so the jumps at the reversals are sharp).
The logger samples every dt; the sampling phase drifts from cycle to cycle, so features are the median over several
phases.
"""
import json
from pathlib import Path
import numpy as np
from cycle_features import cycle_features

POLICY = json.loads((Path(__file__).parent / 'feature_policy.json').read_text())
I_CYC = 100.0
N_HARMONICS = 4000
N_PHASES = 8


def _zp(omega, p):
    _, R1, Q1, g1, Q2, g2 = p
    return R1 / (1 + R1 * Q1 * (1j * omega) ** (1 - g1)) + 1 / (Q2 * (1j * omega) ** (1 - g2))


def voltage(t, p, Th):
    k = np.arange(1, 2 * N_HARMONICS, 2); w0 = np.pi / Th
    coef = 4 * I_CYC / (np.pi * k) * _zp(k * w0, p)
    i = np.where(np.mod(t, 2 * Th) < Th, I_CYC, -I_CYC)
    return p[0] * i + (np.exp(1j * np.outer(t, k * w0)) @ coef).imag


def features(p, Th, dt):
    """Median over sampling phases of: capacitance (mean of charge and discharge Ctd), reversal resistance
    (charge_to_discharge_Rproxy) and bend ((discharge curvature - charge curvature) / 2)."""
    out = []
    for ph in (np.arange(N_PHASES) + 0.5) / N_PHASES * dt:
        t = np.arange(-dt + ph, 2 * Th + dt, dt)
        # one cycle: from the last sample before the charge starts to the last sample before the next charge
        a = np.flatnonzero(t <= 0)[-1]; b = np.flatnonzero(t < 2 * Th)[-1]
        tt = t[a:b + 1]; v = 2.8 + voltage(tt, p, Th)
        f = cycle_features(tt, v, Th, POLICY, grid='native')
        out.append([(f['charge_Ctd_F'] + f['discharge_Ctd_F']) / 2, f['charge_to_discharge_Rproxy_Ohm'],
                    (f['discharge_curvature_V_per_s2'] - f['charge_curvature_V_per_s2']) / 2])
    return np.median(np.array(out), 0)
