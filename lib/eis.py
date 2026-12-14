"""Reading EIS exports and fitting the six-parameter circuit.

Circuit: Z = Rs + R1 / (1 + R1*Q1*(jw)^(1-g1)) + 1 / (Q2*(jw)^(1-g2)), parameters in the order
Rs, R1, Q1, gamma1, Q2, gamma2 (Q in F*s^-gamma; the CPE exponents are 1-gamma).
Only the capacitive part of a spectrum is fitted: the final run of points with Im Z <= 0, high to low frequency.

lab_fit   - port of the laboratory's MATLAB routine model_CPERCPE2.m (lib/matlab_reference/), as in MATLAB:
            Rs = Re Z at the first fitted point, gamma2 and Q2 start from the last two points, R1 = what is left of
            Re Z at the lowest frequency, Q1/gamma1 start from the arc apex; then fminsearchbnd (Nelder-Mead on a
            sine-transformed, bounded copy of Q1, gamma1, Q2; bounds 0-3500, 0-1, 0-3500; TolX = TolFun = 1e-4)
            on the unweighted complex residual. This is fit_v1 of the Checkpoint 1 code, unchanged.
lab_fit_tight - the same start and objective with scipy's bounded Nelder-Mead at very tight tolerances
            (the version used in the first draft; kept as a variant, step 1 compares the two).
joint_fit - all six parameters together: bounded least squares on (model - Z)/|Z|, log scale for Rs, R1, Q1, Q2,
            five starts (the lab fit plus four random perturbations, fixed seed). This is fit_v2 of the
            Checkpoint 1 code, unchanged (lib/checkpoint1_ecm_fit.py).
"""
import numpy as np
from scipy.optimize import brentq, minimize

from config import EIS_FOLDERS, CODE_V, SEED, SWAPPED_FILES
import checkpoint1_ecm_fit as _cp1


def impedance(omega, p):
    Rs, R1, Q1, g1, Q2, g2 = np.asarray(p, float)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        return Rs + R1 / (1 + R1 * Q1 * (1j * omega) ** (1 - g1)) + 1 / (Q2 * (1j * omega) ** (1 - g2))


def read_spectrum(path):
    """All rows of an export: columns number, frequency (Hz), Re Z, Im Z (Ohm), significance, time (s)."""
    rows = []
    for line in open(path, encoding='utf-8-sig', errors='replace'):
        t = line.split()
        if len(t) == 6:
            try:
                rows.append([float(x) for x in t])
            except ValueError:
                pass
    return np.array(rows)


def capacitive(d):
    """Final contiguous run of points with Im Z <= 0 (high to low frequency) -> omega, Z."""
    start = len(d)
    while start > 0 and d[start - 1, 3] <= 0:
        start -= 1
    cap = d[start:]
    return 2 * np.pi * cap[:, 1], cap[:, 2] + 1j * cap[:, 3]


def spectrum_path(cell, carac, V):
    """B7-B8 come from the folder that also holds C12-C14; B1-B6 from the C1-C11 folder."""
    folders = EIS_FOLDERS[::-1] if cell >= 7 else EIS_FOLDERS
    V = SWAPPED_FILES.get((cell, carac, round(V, 1)), V)
    for f in folders:
        p = f / f'B{cell}_C{carac}_V{CODE_V[V]}.txt'
        if p.exists():
            return p
    raise FileNotFoundError(f'B{cell}_C{carac}_V{CODE_V[V]}.txt')


def load(cell, carac, V, f_max=None):
    """Capacitive part of a spectrum; with f_max, only the points at or below f_max (the common band)."""
    d = read_spectrum(spectrum_path(cell, carac, V))
    omega, Z = capacitive(d)
    if f_max is not None:
        m = omega / (2 * np.pi) <= f_max * (1 + 1e-9)
        omega, Z = omega[m], Z[m]
    return omega, Z, d


def lab_fit(omega, Z):
    return np.asarray(_cp1.fit_v1(omega, Z)['parameters'], float)


def lab_fit_tight(omega, Z):
    f = omega / (2 * np.pi)
    Rs = Z[0].real
    slope = (-Z[-1].imag + Z[-2].imag) / (Z[-1].real - Z[-2].real)
    g2 = np.arctan(1 / slope) / (np.pi / 2)
    Q2 = -1 / (Z[-1].imag * (2 * np.pi * f[-1]) ** (1 - g2))
    Zt = Z - (Rs + 1 / ((1j * omega) ** (1 - g2) * Q2))
    R1 = Zt[-1].real
    i = np.where(Zt.real - R1 / 2 > 0)[0][0]
    c = np.polyfit(f[i - 1:i + 1], Zt.real[i - 1:i + 1], 1); f1 = (R1 / 2 - c[1]) / c[0]
    dd = np.polyfit(f[i - 1:i + 1], -Zt.imag[i - 1:i + 1], 1); imax = dd[0] * f1 + dd[1]
    h = lambda x: R1 / 2 * np.sin(x * np.pi / 2) - imax * np.cos(x * np.pi / 2) - imax
    try:
        g1 = 1 - brentq(h, 1e-9, 1 - 1e-9)
    except Exception:
        g1 = 0.5
    Q1 = (1 / (2 * np.pi * R1 ** (1 / (1 - g1)) * f1)) ** (1 - g1)
    cost = lambda q: np.sqrt(np.sum(np.abs(Z[1:] - impedance(omega[1:], (Rs, R1, q[0], q[1], q[2], g2))) ** 2))
    x0 = np.clip([Q1, g1, Q2], [0, 0, 0], [3500, 1, 3500])
    r = minimize(cost, x0, method='Nelder-Mead', bounds=[(0, 3500), (0, 1), (0, 3500)],
                 options=dict(maxfev=100000, maxiter=100000, xatol=1e-10, fatol=1e-14))
    return np.array([Rs, R1, r.x[0], r.x[1], r.x[2], g2])


def joint_fit(omega, Z, start, seed, n_starts=5):
    """Returns the six parameters and the fit flags (e.g. a parameter at its bound)."""
    r = _cp1.fit_v2(omega, Z, start, seed, n_starts=n_starts)
    return r['parameters'], r['flags']


def joint_seed(cell, carac, V):
    return SEED + cell * 100000 + carac * 100 + CODE_V[V]


def common_band():
    """Upper frequency of the common band at each voltage (Hz), written by step 1."""
    import json
    from config import RESULTS
    return {float(k): v for k, v in json.loads((RESULTS / 's01_common_band.json').read_text()).items()}


def rel_residual(omega, Z, p):
    """Mean of |model - Z| / |Z| over the fitted points, %."""
    return 100 * float(np.mean(np.abs(impedance(omega, p) - Z) / np.abs(Z)))


def capacitance(omega, Z):
    """Total capacitance C = -1 / (omega * Im Z)."""
    return -1 / (omega * np.imag(Z))
