"""Step 20 - the 25 C test (steps 16 and 18) with one model across the three EIS voltages (Section IV-B design).

Model A, one Gaussian process per fitting procedure and parameter, is trained on all 40 C rows of the three EIS voltages
(inputs: window one-hot, EIS voltage, ln C_sub) and predicts N2-3 at 2.2, 3.0 and 3.8 V from its C0 sub-cycle
(step 16), once with each window's start voltage and coding. The temperature factor learned on N1-3 (step 18) multiplies
the R1 prediction. N2-3's joint-fit R1 at 2.2 V is not determined by its spectrum (step 18) and is flagged.

In : results/s02_eis_parameters.csv, s03_inputs_subcycle.csv, s09_n23_fits.csv, s09_transfer_N13.csv, s16_n23_subcycle.csv
Out: results/s20_n23_pooled_predictions.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS
from gp import gp_predict, one_hot

START = {'F1': 2.6, 'F2': 3.4, 'F3': 2.7}

if __name__ == '__main__':
    S = pd.read_csv(RESULTS / 's16_n23_subcycle.csv')
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv').drop(columns=['group']); I_ = pd.read_csv(RESULTS / 's03_inputs_subcycle.csv')
    M = pd.read_csv(RESULTS / 's09_n23_fits.csv'); M = M[M.band == 'our band']
    F = pd.read_csv(RESULTS / 's09_transfer_N13.csv'); F = F[F.quantity == 'R'].set_index('V')
    factor = F.N13_measured / F.median_40C
    U = T[T.use & T.V.round(1).isin(VOLTAGES)]
    D = I_.merge(U, on=['cell', 'carac'])
    rows = []
    for fit in FITS:
        for p in PARAMS:
            tf = np.log if p in LOG_PARAMS else (lambda x: x); itf = np.exp if p in LOG_PARAMS else (lambda x: x)
            X = np.c_[one_hot(D.group), D.V, np.log(D.C)]; y = tf(D[f'{p}_{fit}'].values)
            for g in START:
                C = float(S[S.window == g].C_sub.iloc[0])
                x = np.c_[one_hot([g] * 3), np.array(VOLTAGES), np.log([C] * 3)]
                mu = gp_predict(X, y, x)
                for V, m in zip(VOLTAGES, mu):
                    meas = M[np.isclose(M.V, V) & (M.fit == fit)].iloc[0][p]
                    fresh = float(np.median(U[np.isclose(U.V, V) & (U.carac == 1)][f'{p}_{fit}']))
                    rows.append(dict(V=V, fit=fit, p=p, window=g, C_input=C, measured_25C=meas, predicted=float(itf(m)),
                                     fresh_40C_median=fresh))
    R = pd.DataFrame(rows)
    R['error_pct'] = 100 * (R.predicted / R.measured_25C - 1)
    R['fresh40_error_pct'] = 100 * (R.fresh_40C_median / R.measured_25C - 1)
    R['factor_N13'] = np.where(R.p == 'R1', R.V.map(factor), 1.0)
    R['error_corrected_pct'] = 100 * (R.predicted * R.factor_N13 / R.measured_25C - 1)
    R['R1_undetermined'] = (R.p == 'R1') & (R.fit == 'joint') & np.isclose(R.V, 2.2)
    R.to_csv(RESULTS / 's20_n23_pooled_predictions.csv', index=False)
    pd.set_option('display.width', 220)
    G = R.groupby(['V', 'fit', 'p'])[['measured_25C', 'predicted', 'fresh_40C_median', 'error_pct', 'fresh40_error_pct', 'error_corrected_pct']].mean()
    print(G.round(4).to_string())
    print('mean |error| over parameters and window codings (%):')
    print(R.groupby(['V', 'fit']).apply(lambda q: pd.Series({'model': q.error_pct.abs().mean(), 'fresh40': q.fresh40_error_pct.abs().mean()}), include_groups=False).round(1))
    ok = R[(R.p == 'R1') & ~R.R1_undetermined].groupby(['V', 'fit'])[['error_pct', 'error_corrected_pct']].mean()
    print('R1 (determined cases):'); print(ok.round(1))
