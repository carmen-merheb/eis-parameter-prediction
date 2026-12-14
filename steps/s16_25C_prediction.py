"""Step 16 - the sub-cycle model (Model A) trained on all eight 40 C cells, applied to N2-3 at 25 C.

N2-3's sub-cycle comes from the single 100 A charge of its C0 test (step 11 of the cycler file, 0.5 s logging), with the
same rule as at 40 C: Vmin = first sample at or above the start voltage, Vmax = the sample 2 s later. The cell has no
cycling window, so the prediction is made with each window's start voltage and coding (F1: 2.6 V, F2: 3.4 V, F3: 2.7 V).
Model B (with the first EIS) cannot be tested here: N2-3's only EIS is its first one, the value to be predicted.
References: N2-3's measured parameters at 25 C (common-band fits, step 9), and the median first EIS of the eight 40 C
cells (what a no-ageing model would give a fresh cell).

In : results/s03_inputs_subcycle.csv, results/s02_eis_parameters.csv, results/s09_n23_fits.csv, inputs/N2-3/20160912_C0_N2-3.xlsx
Out: results/s16_n23_subcycle.csv, results/s16_n23_predictions.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N23
from gp import gp_predict, one_hot

START = {'F1': 2.6, 'F2': 3.4, 'F3': 2.7}

if __name__ == '__main__':
    d = pd.read_excel(N23 / '20160912_C0_N2-3.xlsx'); s = d[d.Step_Index == 11].reset_index(drop=True)
    t, v, I = s.Step_Time.values, s.Voltage.values, s.Current.median()
    sub = []
    for g, V0 in START.items():
        j = np.flatnonzero(v >= V0)[0]; k = int(round(2 / np.median(np.diff(t))))
        sub.append(dict(window=g, V0=V0, Vmin=v[j], Vmax_2s=v[j + k], C_sub=I * (t[j + k] - t[j]) / (v[j + k] - v[j])))
    S = pd.DataFrame(sub); S.to_csv(RESULTS / 's16_n23_subcycle.csv', index=False)
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv').drop(columns=['group']); I_ = pd.read_csv(RESULTS / 's03_inputs_subcycle.csv')
    M = pd.read_csv(RESULTS / 's09_n23_fits.csv'); M = M[M.band == 'our band']
    rows = []
    for V in VOLTAGES:
        U = T[T.use & np.isclose(T.V, V)]; D = I_.merge(U, on=['cell', 'carac'])
        for fit in FITS:
            meas = M[np.isclose(M.V, V) & (M.fit == fit)].iloc[0]
            for p in PARAMS:
                tf = np.log if p in LOG_PARAMS else (lambda x: x); itf = np.exp if p in LOG_PARAMS else (lambda x: x)
                X = np.c_[one_hot(D.group), np.log(D.C)]; y = tf(D[f'{p}_{fit}'].values)
                first40 = float(np.median(U[U.carac == 1][f'{p}_{fit}']))
                for g in START:
                    x = np.c_[one_hot([g]), np.log(S[S.window == g].C_sub.values)]
                    mu, sd = gp_predict(X, y, x, return_std=True)
                    rows.append(dict(V=V, fit=fit, p=p, window=g, measured_25C=meas[p], predicted=float(itf(mu[0])),
                                     sd_model_scale=float(sd[0]), fresh_40C_median=first40,
                                     train_mean=float(itf(y.mean())), C_input=float(S[S.window == g].C_sub.iloc[0]),
                                     C_train_max=float(D[D.group == g].C.max())))
    R = pd.DataFrame(rows)
    R['error_pct'] = 100 * (R.predicted / R.measured_25C - 1); R['fresh40_error_pct'] = 100 * (R.fresh_40C_median / R.measured_25C - 1)
    R.to_csv(RESULTS / 's16_n23_predictions.csv', index=False)
    pd.set_option('display.width', 220)
    print(S.round(4).to_string(index=False))
    print(R.groupby(['fit', 'window']).apply(lambda q: pd.Series({'mean |error| model (%)': q.error_pct.abs().mean(),
          'mean |error| fresh 40 C median (%)': q.fresh40_error_pct.abs().mean()}), include_groups=False).round(2))
    print(R[R.fit == 'joint'].pivot_table(index=['V', 'p'], columns='window', values='error_pct').round(1))
