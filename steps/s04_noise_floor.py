"""Step 4 - how repeatable the fitted parameters are (Section 3-C, Table II).

Noise of one reading (sigma, total standard deviation of a complex reading relative to |Z|), three estimates:
  pairs - frequencies the potentiostat measures twice (all between 1 and 80 kHz, outside the fitted band):
          sigma = median |Z1 - Z2| / |Z1| / sqrt(ln 4). For complex Gaussian noise |Z1 - Z2| is Rayleigh distributed and
          its median is sqrt(ln 4) x sigma (dividing by sqrt(2) would understate sigma by 17 %). Reference only.
  KK    - inside the common band: residual of a linear Kramers-Kronig (Voigt-series) fit, lib/kk.py, 10 elements
          (sensitivity 8 and 12). Measurement noise plus drift during the sweep.
  joint - inside the common band: residual of the joint fit itself; an upper bound (it also contains model error).
Refit spread: each cell's first EIS (8 cells x 3 voltages) refitted 30 times after adding complex Gaussian noise of the
KK and of the joint-residual size (median per voltage), both fits (joint fit with 5 starts, as in step 1). Spread of a
parameter = mean |refit - noise-free fit| / |noise-free fit| (the same statistic as the prediction error), median over
the 8 cells; the standard deviation is also given.
Trajectory scatter (empirical): for each cell, parameter and fit, a quadratic in the cycle count is fitted through
the cell's characterizations; scatter = mean |residual| / mean value x sqrt(n / (n - 3)). It contains the real
measurement-to-measurement scatter of the fitted values, plus any aging that is not quadratic.

In : inputs/eis_40C, results/s02_eis_parameters.csv, results/s01_common_band.json
Out: results/s04_sigma.csv, results/s04_noise_floor.csv (Table II), results/s04_noise_floor_per_spectrum.csv,
     results/s04_trajectory_scatter.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import EIS_FOLDERS, PARAMS, RESULTS, N_JOBS, VOLTAGES
from eis import read_spectrum, load, lab_fit, joint_fit, impedance, common_band, joint_seed
from kk import kk_sigma

N_REFITS = 30


def pair_sigma():
    rel, freq = [], []
    for path in sorted(EIS_FOLDERS[0].glob('B*_C*_V*.txt')):
        d = read_spectrum(path)
        for f in np.unique(d[:, 1]):
            k = np.flatnonzero(d[:, 1] == f)
            if len(k) == 2:
                z1, z2 = complex(d[k[0], 2], d[k[0], 3]), complex(d[k[1], 2], d[k[1], 3])
                rel.append(abs(z1 - z2) / abs(z1)); freq.append(f)
    return float(np.median(rel) / np.sqrt(np.log(4))), len(rel), min(freq), max(freq)


def inband_sigmas(T, band):
    rows = []
    for r in T.itertuples():
        omega, Z, _ = load(r.cell, r.carac, r.V, band[r.V])
        p = [getattr(r, f'{q}_joint') for q in PARAMS]; res = (impedance(omega, p) - Z) / np.abs(Z)
        rows.append(dict(cell=r.cell, carac=r.carac, V=r.V, kk8=kk_sigma(omega, Z, 8), kk10=kk_sigma(omega, Z, 10),
                         kk12=kk_sigma(omega, Z, 12), joint=float(np.sqrt(np.sum(np.abs(res) ** 2) / (len(Z) - 3)))))
    return pd.DataFrame(rows)


def refits(cell, V, fmax, sigma, level, seed):
    omega, Z, _ = load(cell, 1, V, fmax); rng = np.random.default_rng(seed)
    a0 = lab_fit(omega, Z); b0, _ = joint_fit(omega, Z, a0, joint_seed(cell, 1, V))
    A, B = [], []
    for i in range(N_REFITS):
        Zn = Z + np.abs(Z) * sigma / np.sqrt(2) * (rng.normal(size=len(Z)) + 1j * rng.normal(size=len(Z)))
        try:
            a = lab_fit(omega, Zn); b, _ = joint_fit(omega, Zn, a, seed + i)
            A.append(a); B.append(b)
        except Exception:
            pass
    out = []
    for fit, X, x0 in (('lab', np.array(A), a0), ('joint', np.array(B), b0)):
        out.append(dict(cell=cell, V=V, level=level, sigma_pct=100 * sigma, fit=fit, n_refits=len(X), stat='mean_abs_dev',
                        **dict(zip(PARAMS, 100 * np.mean(np.abs(X - x0), 0) / np.abs(x0)))))
        out.append(dict(cell=cell, V=V, level=level, sigma_pct=100 * sigma, fit=fit, n_refits=len(X), stat='sd',
                        **dict(zip(PARAMS, 100 * np.std(X, 0) / np.abs(x0)))))
    return out


def trajectory_scatter(T):
    rows = []
    for (V, c), q in T.groupby(['V', 'cell']):
        q = q.sort_values('cycles'); n = len(q); x = q.cycles.values / 1e5
        for fit in ('lab', 'joint'):
            for p in PARAMS:
                y = q[f'{p}_{fit}'].values; r = y - np.polyval(np.polyfit(x, y, 2), x)
                rows.append(dict(V=V, cell=c, fit=fit, parameter=p, scatter_pct=100 * np.mean(np.abs(r)) / np.mean(np.abs(y)) * np.sqrt(n / (n - 3))))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv'); T = T[T.use]; band = common_band()
    s_pair, n_pair, f_lo, f_hi = pair_sigma()
    S = inband_sigmas(T, band); S.to_csv(RESULTS / 's04_sigma_per_spectrum.csv', index=False)
    sig = S.groupby('V')[['kk8', 'kk10', 'kk12', 'joint']].median()
    sig['pairs'] = s_pair; sig['n_pairs'] = n_pair; sig['pairs_band_Hz'] = f'{f_lo:.0f}-{f_hi:.0f}'
    sig.to_csv(RESULTS / 's04_sigma.csv')
    print(f'pairs: {n_pair} pairs at {f_lo:.0f}-{f_hi:.0f} Hz, sigma = {100 * s_pair:.3f} %')
    print('in-band sigma (%, median per voltage):'); print((100 * sig[['kk8', 'kk10', 'kk12', 'joint']]).round(3).to_string())

    jobs = [(c, V, level, float(sig.loc[V, col])) for c in range(1, 9) for V in VOLTAGES for level, col in (('KK', 'kk10'), ('joint residual', 'joint'))]
    res = Parallel(n_jobs=N_JOBS)(delayed(refits)(c, V, band[V], s, lv, 1000 + i) for i, (c, V, lv, s) in enumerate(jobs))
    R = pd.DataFrame([r for rr in res for r in rr]); R.to_csv(RESULTS / 's04_noise_floor_per_spectrum.csv', index=False)
    F = R.groupby(['stat', 'level', 'fit'])[PARAMS].median(); F.to_csv(RESULTS / 's04_noise_floor.csv')
    FV = R[R.stat == 'mean_abs_dev'].groupby(['level', 'fit', 'V'])[PARAMS].median(); FV.to_csv(RESULTS / 's04_noise_floor_per_voltage.csv')
    G = trajectory_scatter(T); G.to_csv(RESULTS / 's04_trajectory_scatter.csv', index=False)
    pd.set_option('display.width', 200)
    print('Refit spread, median over 24 spectra (%):'); print(F.round(2).to_string())
    print('Trajectory scatter, median over cells and voltages (%):')
    print(G.groupby(['fit', 'parameter']).scatter_pct.median().unstack()[PARAMS].round(2).to_string())
