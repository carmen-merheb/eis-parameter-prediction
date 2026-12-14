"""Step 6 - the earlier paper's target, total capacitance at 10 mHz and 3.8 V (Section 5-C, Table IV).

C = -1 / (omega Im Z) at the lowest frequency (10 mHz):
  measured  - from the raw 3.8 V spectrum;
  fitted    - from the cell's own lab / joint fit (how well any six-parameter route can do);
  six-param - from the six parameters predicted by each model of step 5;
  direct    - a GP trained on the measured capacitance itself, same inputs, validation and baselines as step 5
              ('+first': change since the cell's C1 capacitance; dx relative to the C3 window; N+first also trains on
              each cell's C1 with change 0 at N = 0).
Mean absolute error in farads over the 62 characterizations, and on the earlier paper's test cells B3 and B8.

In : results/s05_predictions.csv, results/s02_eis_parameters.csv, results/s03_inputs_subcycle.csv, raw 3.8 V spectra
Out: results/s06_capacitance_rows.csv, results/s06_capacitance_summary.csv (Table IV)
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import PARAMS, RESULTS
from eis import read_spectrum, spectrum_path, impedance
from gp import gp_predict, one_hot

MODELS = ['persist', 'sibling', 'sibling+first', 'N', 'S', 'NS', 'N+first', 'S+first', 'NS+first']
W = 2 * np.pi * 0.01
cap = lambda Z: -1 / (W * np.imag(Z))


def measured(cell, carac):
    d = read_spectrum(spectrum_path(cell, carac, 3.8)); i = np.argmin(abs(d[:, 1] - 0.01))
    return -1 / (2 * np.pi * d[i, 1] * d[i, 3])


if __name__ == '__main__':
    B = pd.read_csv(RESULTS / 's05_predictions.csv'); B = B[np.isclose(B.V, 3.8)]
    rows = []
    for fit in ('lab', 'joint'):
        q = B[B.fit == fit].pivot_table(index=['cell', 'carac', 'group'], columns='p', values=['true'] + MODELS)
        for (c, k, g), r in q.iterrows():
            rec = dict(fit=fit, cell=c, carac=k, group=g, measured_F=measured(c, k),
                       fitted_F=cap(impedance(np.array([W]), [r[('true', p)] for p in PARAMS]))[0])
            for m in MODELS:
                rec[m] = cap(impedance(np.array([W]), [r[(m, p)] for p in PARAMS]))[0]
            rows.append(rec)
    R = pd.DataFrame(rows)

    # direct GP on the measured capacitance
    D = R[R.fit == 'lab'][['cell', 'carac', 'group', 'measured_F']].reset_index(drop=True)
    I = pd.read_csv(RESULTS / 's03_inputs_subcycle.csv')[['cell', 'carac', 'C']]
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv'); T = T[np.isclose(T.V, 3.8) & T.use][['cell', 'carac', 'cycles']]
    D = D.merge(I, on=['cell', 'carac']).merge(T, on=['cell', 'carac'])
    D['x'] = np.log(D.C); D['n'] = D.cycles / 1e5; D['dx'] = D.x - D.cell.map(D[D.carac == 3].set_index('cell').x)
    c1 = {c: measured(c, 1) for c in range(1, 9)}; D['c1'] = D.cell.map(c1)
    X = {'N': lambda d: np.c_[one_hot(d.group), d.n], 'S': lambda d: np.c_[one_hot(d.group), d.x], 'NS': lambda d: np.c_[one_hot(d.group), d.n, d.x]}
    Xf = {'N': lambda d: np.c_[one_hot(d.group), d.n], 'S': lambda d: np.c_[one_hot(d.group), d.dx, d.x], 'NS': lambda d: np.c_[one_hot(d.group), d.n, d.dx, d.x]}
    out = {m: np.zeros(len(D)) for m in MODELS}
    for c in range(1, 9):
        tr, te = (D.cell != c).values, (D.cell == c).values
        out['persist'][te] = c1[c]
        Dt, De = D[tr], D[te]
        sib = [q.sort_values('cycles') for _, q in Dt[Dt.group == De.group.iloc[0]].groupby('cell')]
        out['sibling'][te] = np.mean([np.interp(De.cycles, q.cycles, q.measured_F) for q in sib], 0)
        out['sibling+first'][te] = c1[c] + np.mean([np.interp(De.cycles, q.cycles, q.measured_F - q.c1) for q in sib], 0)
        c1rows = pd.DataFrame(dict(cell=Dt.cell.unique())); c1rows['group'] = c1rows.cell.map(Dt.drop_duplicates('cell').set_index('cell').group)
        c1rows['n'] = 0.0; c1rows['measured_F'] = c1rows.cell.map(c1); c1rows['c1'] = c1rows.measured_F
        for k in X:
            out[k][te] = gp_predict(X[k](Dt), Dt.measured_F.values, X[k](De))
            trf = Dt if k != 'N' else pd.concat([Dt, c1rows], ignore_index=True)
            out[k + '+first'][te] = c1[c] + gp_predict(Xf[k](trf), (trf.measured_F - trf.c1).values, Xf[k](De))
    for m, v in out.items():
        D[m] = v
    D['fit'] = 'direct'; D['fitted_F'] = np.nan
    R = pd.concat([R, D[R.columns]], ignore_index=True); R.to_csv(RESULTS / 's06_capacitance_rows.csv', index=False)

    out = []
    for fit in ('lab', 'joint', 'direct'):
        for name, sel in (('all cells', R.fit == fit), ('cells 3 and 8', (R.fit == fit) & R.cell.isin([3, 8]))):
            q = R[sel]; rec = dict(source=fit, rows=name, n=len(q), mean_measured_F=q.measured_F.mean(),
                                   fit_MAE_F=np.mean(abs(q.fitted_F - q.measured_F)))
            for m in MODELS:
                rec[m] = np.mean(abs(q[m] - q.measured_F))
            out.append(rec)
    S = pd.DataFrame(out); S.to_csv(RESULTS / 's06_capacitance_summary.csv', index=False)
    pd.set_option('display.width', 220); print('Table IV - MAE on C(10 mHz, 3.8 V), F:'); print(S.round(1).to_string(index=False))
