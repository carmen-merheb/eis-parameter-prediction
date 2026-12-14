"""Step 22 - forecasting a cell's next EIS from its last one, with one model across the three EIS voltages.

Same protocol as step 11 (origin C_o, targets h = 1, 2, 3 characterizations later; training data = everything measured
up to C_o for all eight cells, the cell's own past included; characterization index used as time), but the sub-cycle
model is the single Gaussian process of step 19 (inputs: window one-hot, EIS voltage, ln C_sub), trained on all three
voltages at once:
  hold - the last measured value, y(C_o)
  S1   - y(C_o) + f(target) - f(origin), f the pooled GP trained on the absolute values (modelled scale) up to C_o
Skill = 1 - error(S1) / error(hold), error as in step 17, mean over the six parameters; cells_better = number of
cells whose own error is lower with S1 than with hold.

In : results/s02_eis_parameters.csv, results/s03_inputs_subcycle.csv
Out: results/s22_forecast_predictions.csv, results/s22_forecast_summary.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib')); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N_JOBS
from gp import gp_predict, one_hot
from s05_benchmark import design, tables

HORIZONS = (1, 2, 3)
CACHE = RESULTS / 'cache_s22'


def job(fit, p):
    path = CACHE / f'{fit}_{p}.csv'
    if path.exists():
        return pd.read_csv(path).to_dict('records')
    T, I = tables(); parts = []
    for V in VOLTAGES:
        D, y1, tf = design(V, fit, p, T, I); D = D.copy(); D['V'] = V; parts.append(D)
    D = pd.concat(parts, ignore_index=True)
    itf = np.exp if p in LOG_PARAMS else (lambda v: v)
    Xf = lambda d: np.c_[one_hot(d.group), d.V, d.x]
    order = sorted(D.carac.unique()); rows = []
    for o in order:
        targets = [k for k in order if k > o][:max(HORIZONS)]
        if not targets:
            continue
        tr = D[D.carac <= o]; te = D[D.carac.isin([o] + targets)]
        f = pd.Series(gp_predict(Xf(tr), tr.y.values, Xf(te)), index=te.index)
        for h, kk in enumerate(targets, start=1):
            for r in D[D.carac == kk].itertuples():
                io = D[(D.carac == o) & (D.cell == r.cell) & np.isclose(D.V, r.V)].index
                if len(io) == 0:
                    continue
                io = io[0]
                rows.append(dict(V=r.V, fit=fit, p=p, cell=r.cell, origin=o, target=kk, horizon=h, true=getattr(r, f'{p}_{fit}'),
                                 hold=float(itf(D.y[io])), S1=float(itf(D.y[io] + f[r.Index] - f[io]))))
    CACHE.mkdir(exist_ok=True); pd.DataFrame(rows).to_csv(path, index=False)
    print('forecast', fit, p, 'done', flush=True)
    return rows


def nmae(pred, true):
    return 100 * np.abs(pred - true).sum() / np.abs(true).sum()


def mop(q, m):
    return np.mean([nmae(g[m], g.true) for _, g in q.groupby('p')])


if __name__ == '__main__':
    R = pd.DataFrame([r for rr in Parallel(n_jobs=N_JOBS)(delayed(job)(f, p) for f in FITS for p in PARAMS) for r in rr])
    R.to_csv(RESULTS / 's22_forecast_predictions.csv', index=False)
    out = []
    for (V, fit, h), q in R.groupby(['V', 'fit', 'horizon']):
        cells = sorted(q.cell.unique())
        better = sum(mop(q[q.cell == c], 'S1') < mop(q[q.cell == c], 'hold') for c in cells)
        e_h, e_s = mop(q, 'hold'), mop(q, 'S1')
        out.append(dict(V=V, fit=fit, horizon=h, n_rows=len(q) // 6, hold=e_h, S1=e_s, skill=1 - e_s / e_h, cells_better=better, n_cells=len(cells)))
    S = pd.DataFrame(out); S.to_csv(RESULTS / 's22_forecast_summary.csv', index=False)
    pd.set_option('display.width', 200); print(S.round(3).to_string(index=False))
    print('skill range:', round(S.skill.min(), 3), round(S.skill.max(), 3))
