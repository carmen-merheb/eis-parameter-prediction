"""Step 18 - why the 25 C error of R1 is large, and a temperature correction learned on a second cell (Section 5-E).

1. Profile of R1 for N2-3 (our band): R1 held at fixed values 0.15-1.2 mOhm, the other five parameters fitted
   (least squares on (model - Z)/|Z|, started from the lab and the joint fit), mean |model - Z|/|Z| recorded.
   A flat profile means R1 is not determined by the spectrum.
   The same test on B1-B8's first EIS at 40 C: residual with R1 at 0.5x and 2x its joint-fit value.
2. Temperature factor from N1-3 (a second 25 C cell; only its resistance at 100 mHz is available):
   f_V = R_100mHz(N1-3) / median R_100mHz(B1-B8, first EIS, 40 C), from step 9. N2-3 is not used to learn it.
   Model A's R1 prediction for N2-3 (step 16, mean over the three window codings) is multiplied by f_V.
   Rs is not scaled (scaling it overshoots).

In : results/s09_n23_fits.csv, s09_transfer_N13.csv, s16_n23_predictions.csv, s01_eis_fits.csv, N2-3 V1/V3/V5.txt
Out: results/s18_R1_profile.csv, s18_R1_identifiability_40C.csv, s18_temperature_correction.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from config import N23, PARAMS, RESULTS
from eis import read_spectrum, capacitive, impedance, rel_residual, common_band, load

N23_FILE = {2.2: 'V1.txt', 3.0: 'V3.txt', 3.8: 'V5.txt'}
R1_GRID = np.linspace(0.15e-3, 1.2e-3, 22)


def fit_fixed_R1(om, Z, R1, starts):
    def res(x):
        e = (impedance(om, [x[0], R1, *x[1:]]) - Z) / np.abs(Z)
        return np.r_[e.real, e.imag]
    best = None
    for s in starts:
        o = least_squares(res, [s[0], s[2], s[3], s[4], s[5]], bounds=([1e-6, 1, 0, 1, 0], [5e-3, 2e4, 1, 2e4, 1]),
                          x_scale=[1e-4, 100, 0.1, 100, 0.01])
        if best is None or o.cost < best.cost:
            best = o
    p = [best.x[0], R1, *best.x[1:]]
    return p, rel_residual(om, Z, p)


if __name__ == '__main__':
    fs = common_band()
    F = pd.read_csv(RESULTS / 's09_n23_fits.csv'); F = F[F.band == 'our band']
    rows = []
    for V, fn in N23_FILE.items():
        om, Z = capacitive(read_spectrum(N23 / fn)); m = om / (2 * np.pi) <= fs[V] * (1 + 1e-9); om, Z = om[m], Z[m]
        starts = [F[np.isclose(F.V, V) & (F.fit == ft)][PARAMS].iloc[0].values for ft in ('lab', 'joint')]
        for R1 in R1_GRID:
            p, rr = fit_fixed_R1(om, Z, R1, starts)
            rows.append(dict(V=V, R1_mOhm=R1 * 1e3, residual_pct=rr, **dict(zip(PARAMS, p))))
    P = pd.DataFrame(rows); P.to_csv(RESULTS / 's18_R1_profile.csv', index=False)

    S01 = pd.read_csv(RESULTS / 's01_eis_fits.csv'); rows = []
    for c in range(1, 9):
        for V in N23_FILE:
            om, Z, _ = load(c, 1, V, fs[V])
            q = S01[(S01.cell == c) & (S01.carac == 1) & np.isclose(S01.V, V)].iloc[0]
            pj = [q[f'{x}_joint'] for x in PARAMS]; pl = [q[f'{x}_lab'] for x in PARAMS]
            r = dict(cell=c, V=V, R1_joint=pj[1], residual_free_pct=rel_residual(om, Z, pj))
            for k in (0.5, 2.0):
                r[f'residual_R1x{k}_pct'] = fit_fixed_R1(om, Z, pj[1] * k, [pj, pl])[1]
            rows.append(r)
    pd.DataFrame(rows).to_csv(RESULTS / 's18_R1_identifiability_40C.csv', index=False)

    T = pd.read_csv(RESULTS / 's09_transfer_N13.csv'); T = T[T.quantity == 'R'].set_index('V')
    f = T.N13_measured / T.median_40C
    Pr = pd.read_csv(RESULTS / 's16_n23_predictions.csv'); rows = []
    for (V, fit, p), g in Pr.groupby(['V', 'fit', 'p']):
        meas, pred = g.measured_25C.iloc[0], g.predicted.mean(); k = f[V] if p == 'R1' else 1.0
        prof = P[np.isclose(P.V, V)]; flat = prof[prof.residual_pct <= prof.residual_pct.min() + 0.02].R1_mOhm
        rows.append(dict(V=V, fit=fit, param=p, measured_25C=meas, predicted=pred, factor_N13=k,
                         error_pct=100 * (pred / meas - 1), error_corrected_pct=100 * (pred * k / meas - 1),
                         R1_fits_equally_from_mOhm=flat.min() if p == 'R1' else np.nan,
                         R1_fits_equally_to_mOhm=flat.max() if p == 'R1' else np.nan))
    pd.DataFrame(rows).to_csv(RESULTS / 's18_temperature_correction.csv', index=False)
    print(pd.DataFrame(rows).query("param == 'R1'").round(3).to_string(index=False))
