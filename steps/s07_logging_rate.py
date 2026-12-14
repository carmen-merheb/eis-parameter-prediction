"""Step 7 - which parameters can be read from time-domain data, as a function of the logging interval
(Section 5-D, Fig. 4).

For each cell's first EIS at 2.2 V (lab fit): the exact voltage response to a 100 A step from rest (lib/td.py),
sampled every dt over 10 s (dt = 0.5 s ... 10 ms), with Gaussian voltage noise (SIGMA_V) added and then rounded to
the logger's 0.308 mV resolution; 5 noise draws per cell and dt. All six parameters are fitted back by bounded least
squares from up to 30 random starts (fixed seed); the search stops early once the residual is at the noise level
(cost <= 1.1 x the expected cost of pure noise, after at least 5 starts). Error = |recovered / true - 1|, median
over the draws.
Cramer-Rao bound (optimizer-free check): from the Jacobian J of the sampled response with respect to
(ln Rs, ln R1, ln Q1, gamma1, ln Q2, gamma2), Fisher information J^T J / s^2 with s^2 = SIGMA_V^2 + q^2 / 12; the bound
on the relative standard deviation is sqrt(diag(F^-1)) (divided by the value for gamma1, gamma2).

In : results/s02_eis_parameters.csv
Out: results/s07_logging_rate.csv (one row per cell, dt and draw), results/s07_crb.csv (one row per cell and dt)
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import least_squares
from config import PARAMS, RESULTS, N_JOBS
from td import step

DTS = (0.5, 0.2, 0.1, 0.05, 0.02, 0.01)
Q_LOGGER = 0.308e-3                       # V per logger step
SIGMA_V = 0.3e-3                          # V, voltage noise before rounding (about one logger step; assumption)
I_STEP, T_WINDOW, N_STARTS, N_DRAWS = 100.0, 10.0, 30, 5
LO = np.array([1e-4, 1e-5, 10, 0.0, 500, 0.0]); HI = np.array([5e-3, 5e-3, 1e5, 0.9, 1e4, 0.3])
tx = lambda p: np.r_[np.log(p[:3]), p[3], np.log(p[4]), p[5]]
tp = lambda x: np.r_[np.exp(x[:3]), x[3], np.exp(x[4]), x[5]]


def crb(p, t):
    x0 = tx(p); h = 1e-6; J = []
    for i in range(6):
        e = np.zeros(6); e[i] = h
        J.append((I_STEP * step(t, tp(x0 + e)) - I_STEP * step(t, tp(x0 - e))) / (2 * h))
    J = np.array(J).T; F = J.T @ J / (SIGMA_V ** 2 + Q_LOGGER ** 2 / 12)
    sd = np.sqrt(np.diag(np.linalg.pinv(F)))
    sd[[3, 5]] = sd[[3, 5]] / p[[3, 5]]          # gamma: absolute sd -> relative
    return 100 * sd


def one_cell(cell, p, seed):
    rng = np.random.default_rng(seed); rows, crows = [], []
    for dt in DTS:
        t = np.arange(dt, T_WINDOW + 1e-9, dt); v0 = I_STEP * step(t, p)
        crows.append(dict(cell=f'B{cell}', dt_s=dt, **dict(zip(PARAMS, crb(p, t)))))
        for draw in range(N_DRAWS):
            v = np.round((v0 + rng.normal(0, SIGMA_V, len(t))) / Q_LOGGER) * Q_LOGGER
            best = None; noise_cost = 0.5 * len(t) * (1e3 * np.sqrt(SIGMA_V ** 2 + Q_LOGGER ** 2 / 12)) ** 2
            for k in range(N_STARTS):
                if best is not None and k >= 5 and best.cost <= 1.1 * noise_cost:
                    break
                x0 = tx(LO) + (tx(HI) - tx(LO)) * rng.uniform(0.05, 0.95, 6)
                s = least_squares(lambda x: (I_STEP * step(t, tp(x)) - v) * 1e3, x0, bounds=(tx(LO), tx(HI)), x_scale='jac')
                if best is None or s.cost < best.cost:
                    best = s
            rows.append(dict(cell=f'B{cell}', dt_s=dt, draw=draw, **dict(zip(PARAMS, np.abs(tp(best.x) / p - 1) * 100))))
    print(f'B{cell} done', flush=True)
    return rows, crows


if __name__ == '__main__':
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv')
    jobs = []
    for cell in range(1, 9):
        r = T[(T.cell == cell) & (T.carac == 1) & np.isclose(T.V, 2.2)].iloc[0]
        jobs.append((cell, np.array([r[f'{n}_lab'] for n in PARAMS]), 100 + cell))
    res = Parallel(n_jobs=N_JOBS)(delayed(one_cell)(*j) for j in jobs)
    d = pd.DataFrame([r for rr, _ in res for r in rr]); c = pd.DataFrame([r for _, cc in res for r in cc])
    d.to_csv(RESULTS / 's07_logging_rate.csv', index=False); c.to_csv(RESULTS / 's07_crb.csv', index=False)
    pd.set_option('display.width', 200)
    per_cell = d.groupby(['cell', 'dt_s'])[PARAMS].median().reset_index()
    print('recovered: median over cells of the per-cell median error (%):'); print(per_cell.groupby('dt_s')[PARAMS].median().round(2).to_string())
    print('Cramer-Rao bound on the relative SD, median over cells (%):'); print(c.groupby('dt_s')[PARAMS].median().round(2).to_string())
