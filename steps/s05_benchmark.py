"""Step 5 - leave-one-cell-out prediction of the six parameters at 2.2, 3.0 and 3.8 V, lab and joint fits
(Section 5-A/B, Table III, Figs. 2-3).

Each cell is left out in turn; models are trained on the other seven and scored on its characterizations with cycling
data (C2-C8, C10 for B1-B6; C2-C8 for B7-B8; minus spectra left out by the outlier rule).
Baselines (no training):
  persist      - the cell's first EIS (C1), unchanged (no ageing);
  sibling      - mean of the same-group cells at the same cycle count (they share the cycling schedule);
  sibling+first- the cell's C1 value plus the siblings' mean change since their C1.
GP models (lib/gp.py; log scale for Rs, R1, Q1, Q2), inputs = cycling window plus
  N = cycle count / 1e5,  S = ln C_sub (step 3),  NS = both.
  '+first': the target is the change since the cell's C1, added back. N+first also trains on each training cell's C1
  (change 0 at N = 0). The sub-cycle variants also get dx = ln C_sub - ln C_sub at the cell's C3 window (C3 is the first
  window after the change of half-cycle at cycle 3141 in F1/F2, so dx carries no protocol jump).
Error = mean |pred - true| / mean |true|, %. The GP's predictive standard deviation (in the modelled scale) is kept
for the interval-coverage check of step 10.

In : results/s02_eis_parameters.csv, results/s03_inputs_subcycle.csv
Out: results/s05_predictions.csv, results/s05_summary.csv
Runtime: about 15 min on 2 cores (LIC_JOBS for more); finished parts are kept in results/cache_s05 (resumes).
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N_JOBS
from gp import gp_predict, one_hot

GP_MODELS = ['N', 'S', 'NS', 'N+first', 'S+first', 'NS+first']
MODELS = ['persist', 'sibling', 'sibling+first'] + GP_MODELS
REF_CARAC = 3
CACHE = RESULTS / 'cache_s05'


def tables():
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv').drop(columns=['group'])
    I = pd.read_csv(RESULTS / 's03_inputs_subcycle.csv')
    return T, I


def design(V, fit, p, T, I):
    """Rows with cycling data (D) and the cells' C1 values (first), in the modelled scale."""
    tf = np.log if p in LOG_PARAMS else (lambda v: v)
    U = T[T.use & np.isclose(T.V, V)]
    D = I.merge(U, on=['cell', 'carac']).copy()
    D['x'] = np.log(D.C); D['n'] = D.cycles / 1e5
    D['dx'] = D.x - D.cell.map(D[D.carac == REF_CARAC].set_index('cell').x)
    D['y'] = tf(D[f'{p}_{fit}'])
    first = U[U.carac == 1].set_index('cell')
    y1 = tf(first[f'{p}_{fit}'])
    D['y1'] = D.cell.map(y1)
    return D, y1, tf


X = {'N': lambda d: np.c_[one_hot(d.group), d.n], 'S': lambda d: np.c_[one_hot(d.group), d.x],
     'NS': lambda d: np.c_[one_hot(d.group), d.n, d.x]}
XF = {'N': lambda d: np.c_[one_hot(d.group), d.n], 'S': lambda d: np.c_[one_hot(d.group), d.dx, d.x],
      'NS': lambda d: np.c_[one_hot(d.group), d.n, d.dx, d.x]}


def c1_rows(cells, y1, D):
    """Change 0 at N = 0 for each training cell (used by N+first only)."""
    g = D.drop_duplicates('cell').set_index('cell').group
    return pd.DataFrame(dict(cell=list(cells), group=[g[c] for c in cells], n=0.0, y=[y1[c] for c in cells], y1=[y1[c] for c in cells]))


def job(V, fit, p):
    path = CACHE / f'{V}_{fit}_{p}.csv'
    if path.exists():
        return pd.read_csv(path).to_dict('records')
    T, I = tables(); D, y1, tf = design(V, fit, p, T, I)
    itf = np.exp if p in LOG_PARAMS else (lambda v: v)
    rows = []
    for c in sorted(D.cell.unique()):
        tr, te = D[D.cell != c], D[D.cell == c]
        out, sd = {}, {}
        out['persist'] = np.full(len(te), y1[c])
        # siblings share the cycle counts; interpolating each sibling's trajectory in cycles also covers a
        # characterization a sibling lacks (a spectrum left out)
        sib = [q.sort_values('cycles') for _, q in tr[tr.group == te.group.iloc[0]].groupby('cell')]
        m = np.mean([np.interp(te.cycles, q.cycles, q.y) for q in sib], 0)
        dm = np.mean([np.interp(te.cycles, q.cycles, q.y - q.y1) for q in sib], 0)
        out['sibling'] = m; out['sibling+first'] = y1[c] + dm
        for k in X:
            out[k], sd[k] = gp_predict(X[k](tr), tr.y.values, X[k](te), return_std=True)
            trf = tr if k != 'N' else pd.concat([tr, c1_rows(tr.cell.unique(), y1, tr)], ignore_index=True)
            mu, s = gp_predict(XF[k](trf), (trf.y - trf.y1).values, XF[k](te), return_std=True)
            out[f'{k}+first'], sd[f'{k}+first'] = y1[c] + mu, s
        for i, r in enumerate(te.itertuples()):
            rec = dict(V=V, fit=fit, p=p, cell=c, group=r.group, carac=r.carac, cycles=r.cycles, true=getattr(r, f'{p}_{fit}'),
                       true_t=r.y)
            for k, v in out.items():
                rec[k] = float(itf(v[i])); rec[f'{k}_t'] = float(v[i])
            for k, v in sd.items():
                rec[f'{k}_sd'] = float(v[i])
            rows.append(rec)
    CACHE.mkdir(exist_ok=True); pd.DataFrame(rows).to_csv(path, index=False)
    print(V, fit, p, 'done', flush=True)
    return rows


def nmae(pred, true):
    return 100 * np.mean(np.abs(pred - true)) / np.mean(np.abs(true))


if __name__ == '__main__':
    jobs = [(V, fit, p) for V in VOLTAGES for fit in FITS for p in PARAMS]
    res = Parallel(n_jobs=N_JOBS)(delayed(job)(*j) for j in jobs)
    R = pd.DataFrame([r for rr in res for r in rr]); R.to_csv(RESULTS / 's05_predictions.csv', index=False)
    S = R.groupby(['V', 'fit', 'p']).apply(lambda q: pd.Series({m: nmae(q[m], q.true) for m in MODELS} | {'n': len(q)}),
                                           include_groups=False).reset_index()
    S.to_csv(RESULTS / 's05_summary.csv', index=False)
    pd.set_option('display.width', 250)
    print('Mean over the six parameters (%):'); print(S.groupby(['V', 'fit'], sort=False)[MODELS].mean().round(2).to_string())
