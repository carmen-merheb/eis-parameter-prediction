"""Step 19 - one model across the three EIS voltages (the design of the paper's Section IV-B).

Model A (S) and Model B (S+first) as in step 5, but one Gaussian process per fitting procedure and parameter is
trained on the rows of all three EIS voltages, with the EIS voltage (2.2, 3.0, 3.8 V) as an extra continuous input
(its own length scale in the ARD kernel of lib/gp.py). Leave-one-cell-out: all rows of the held-out cell, at every
voltage, are left out. Errors per EIS voltage as in step 17 (mean over the six parameters of
sum|pred - true| / sum|true|), 2000 bootstrap resamples of the cells (seed 0), paired differences against the
baselines of step 5 (no ageing, sibling, sibling + first EIS) and against the separate-model design of step 5.

In : results/s02_eis_parameters.csv, results/s03_inputs_subcycle.csv, results/s05_predictions.csv
Out: results/s19_pooled_predictions.csv, s19_bootstrap.csv, s19_paired.csv, s19_per_parameter.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib')); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N_JOBS
from gp import gp_predict, one_hot
from s05_benchmark import tables, design

CACHE = RESULTS / 'cache_s19'


def job(fit, p):
    path = CACHE / f'{fit}_{p}.csv'
    if path.exists():
        return pd.read_csv(path).to_dict('records')
    T, I = tables()
    parts = []
    for V in VOLTAGES:
        D, y1, tf = design(V, fit, p, T, I); D = D.copy(); D['V'] = V; parts.append(D)
    D = pd.concat(parts, ignore_index=True)
    itf = np.exp if p in LOG_PARAMS else (lambda v: v)
    XA = lambda d: np.c_[one_hot(d.group), d.V, d.x]
    XB = lambda d: np.c_[one_hot(d.group), d.V, d.dx, d.x]
    rows = []
    for c in sorted(D.cell.unique()):
        tr, te = D[D.cell != c], D[D.cell == c]
        a = gp_predict(XA(tr), tr.y.values, XA(te))
        b = te.y1.values + gp_predict(XB(tr), (tr.y - tr.y1).values, XB(te))
        for i, r in enumerate(te.itertuples()):
            rows.append(dict(V=r.V, fit=fit, p=p, cell=c, carac=r.carac, true=getattr(r, f'{p}_{fit}'),
                             A1=float(itf(a[i])), B1=float(itf(b[i]))))
    CACHE.mkdir(exist_ok=True); pd.DataFrame(rows).to_csv(path, index=False)
    print(fit, p, 'done', flush=True)
    return rows


def nm(q, m):
    return 100 * np.abs(q[m] - q.true).sum() / np.abs(q.true).sum()


def mop(q, m):
    return np.mean([nm(g, m) for _, g in q.groupby('p')])


if __name__ == '__main__':
    res = Parallel(n_jobs=N_JOBS)(delayed(job)(f, p) for f in FITS for p in PARAMS)
    R = pd.DataFrame([r for rr in res for r in rr]).drop(columns='true')
    P5 = pd.read_csv(RESULTS / 's05_predictions.csv')[['V', 'fit', 'p', 'cell', 'carac', 'true', 'persist', 'sibling', 'sibling+first', 'S', 'S+first']]
    R = R.merge(P5, on=['V', 'fit', 'p', 'cell', 'carac'], how='inner')
    R.to_csv(RESULTS / 's19_pooled_predictions.csv', index=False)
    # A1/B1: Model A/B, one model across voltages; S/S+first: separate model per voltage (step 5)
    M = ['persist', 'sibling', 'sibling+first', 'A1', 'B1', 'S', 'S+first']
    PAIRS = [('A1', 'persist'), ('A1', 'sibling'), ('B1', 'sibling+first'), ('A1', 'S'), ('B1', 'S+first')]
    rng = np.random.default_rng(0); B, PR = [], []
    for (V, fit), q in R.groupby(['V', 'fit']):
        cells = np.array(sorted(q.cell.unique())); by = {c: q[q.cell == c] for c in cells}
        point = {m: mop(q, m) for m in M}
        boots = pd.DataFrame([{m: mop(qq, m) for m in M} for qq in
                              (pd.concat([by[c] for c in rng.choice(cells, len(cells))]) for _ in range(2000))])
        pc = {m: np.array([mop(by[c], m) for c in cells]) for m in M}
        for m in M:
            B.append(dict(V=V, fit=fit, model=m, error=point[m], lo=boots[m].quantile(.025), hi=boots[m].quantile(.975)))
        for a, b in PAIRS:
            d = boots[a] - boots[b]
            PR.append(dict(V=V, fit=fit, a=a, b=b, diff=point[a] - point[b], lo=d.quantile(.025), hi=d.quantile(.975),
                           cells_a_better=int((pc[a] < pc[b]).sum())))
    B, PR = pd.DataFrame(B), pd.DataFrame(PR)
    B.to_csv(RESULTS / 's19_bootstrap.csv', index=False); PR.to_csv(RESULTS / 's19_paired.csv', index=False)
    PP = R.groupby(['fit', 'p']).apply(lambda q: pd.Series({m: nm(q, m) for m in M}), include_groups=False).reset_index()
    PP.to_csv(RESULTS / 's19_per_parameter.csv', index=False)
    pd.set_option('display.width', 250)
    print(B.assign(s=B.apply(lambda r: f'{r.error:.2f} [{r.lo:.2f}, {r.hi:.2f}]', axis=1)).pivot_table(index=['V', 'fit'], columns='model', values='s', aggfunc='first')[M].to_string())
    print(PR.round(2).to_string(index=False))
    print(PP.round(2).to_string(index=False))
