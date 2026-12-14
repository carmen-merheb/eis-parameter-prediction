"""Step 11 - time-forward test: forecasting a cell's next EIS from its last one (Section 5-B).

The realistic use: a cell's EIS was last measured at characterization C_o (the origin); cycling continues and its
cycle count and sub-cycle capacitance keep being logged; predict its EIS h characterizations later (h = 1, 2, 3).
Training data = everything measured up to C_o, for all eight cells (the cell's own past included); the
characterization index is used as time, assuming all cells were characterized together as their shared numbering
suggests. Origins and targets are the characterizations with cycling data (C2-C8, C10 for B1-B6; C2-C8 for B7-B8).
  hold     - baseline: the last measured value, y(C_o);
  N, S, NS - y(C_o) + f(z_target) - f(z_origin), with f a GP (lib/gp.py; same inputs as step 5) trained on the
             absolute values (modelled scale) measured up to C_o; N also uses every cell's C1 at N = 0.
  trends   - y(C_o) + slope x (g(n_target) - g(n_origin)), g = n, sqrt(n) or log(n + 1000), slope fitted (least
             squares) through the cell's own values up to C_o ('own') or through its group's mean values ('group').
Skill = 1 - error(model) / error(hold), error = mean |pred - true| / mean |true| per parameter, averaged over the six.

In : results/s02_eis_parameters.csv, results/s03_inputs_subcycle.csv
Out: results/s11_predictions.csv, results/s11_summary.csv (per voltage, fit, horizon), results/s11_trends.csv,
     results/s11_summary_rest.csv (the same, split into forecasts within C2-C8 and forecasts across the three-month rest)
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib')); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N_JOBS
from gp import gp_predict, one_hot
from s05_benchmark import design, tables, X

HORIZONS = (1, 2, 3)
CACHE = RESULTS / 'cache_s11'


def job(V, fit, p):
    path = CACHE / f'{V}_{fit}_{p}.csv'
    if path.exists():
        return pd.read_csv(path).to_dict('records')
    T, I = tables(); D, y1, tf = design(V, fit, p, T, I)
    itf = np.exp if p in LOG_PARAMS else (lambda v: v)
    U = T[T.use & np.isclose(T.V, V) & (T.carac == 1)]
    C1 = pd.DataFrame(dict(cell=U.cell.values, group=D.drop_duplicates('cell').set_index('cell').group.reindex(U.cell).values,
                           n=0.0, y=tf(U[f'{p}_{fit}']).values, carac=1))
    order = sorted(D.carac.unique()); rows = []
    for o in order:
        tr = D[D.carac <= o]; targets = [k for k in order if k > o][:max(HORIZONS)]
        if not targets:
            continue
        te_o = D[D.carac == o].set_index('cell')
        f = {}
        for k in X:
            trk = tr if k != 'N' else pd.concat([tr, C1], ignore_index=True)
            te_all = D[D.carac.isin([o] + targets)]
            f[k] = pd.Series(gp_predict(X[k](trk), trk.y.values, X[k](te_all)), index=te_all.index)
        for h, kk in enumerate(targets, start=1):
            for r in D[D.carac == kk].itertuples():
                if r.cell not in te_o.index:
                    continue
                io = D[(D.carac == o) & (D.cell == r.cell)].index[0]
                rec = dict(V=V, fit=fit, p=p, cell=r.cell, group=r.group, origin=o, target=kk, horizon=h,
                           true=getattr(r, f'{p}_{fit}'), hold=float(itf(D.y[io])))
                for k in X:
                    rec[k] = float(itf(D.y[io] + f[k][r.Index] - f[k][io]))
                rows.append(rec)
    CACHE.mkdir(exist_ok=True); pd.DataFrame(rows).to_csv(path, index=False)
    print('time-forward', V, fit, p, 'done', flush=True)
    return rows


TRENDS = {'n': lambda n: n, 'sqrt': np.sqrt, 'log': lambda n: np.log(n + 1000)}


def trends(R):
    T, I = tables(); out = []
    for (V, fit, p), q in R.groupby(['V', 'fit', 'p']):
        D, y1, tf = design(V, fit, p, T, I); itf = np.exp if p in LOG_PARAMS else (lambda v: v)
        U = T[T.use & np.isclose(T.V, V) & (T.carac == 1)]
        grp = D.drop_duplicates('cell').set_index('cell').group
        full = pd.concat([D[['cell', 'group', 'carac', 'cycles', 'y']],
                          pd.DataFrame(dict(cell=U.cell.values, group=grp.reindex(U.cell).values, carac=1, cycles=0.0, y=tf(U[f'{p}_{fit}']).values))])
        for r in q.itertuples():
            o = full[(full.cell == r.cell) & (full.carac == r.origin)].iloc[0]
            nk = D[(D.cell == r.cell) & (D.carac == r.target)].cycles.iloc[0]
            rec = dict(V=V, fit=fit, p=p, horizon=r.horizon, origin=r.origin, target=r.target, true=r.true, hold=r.hold)
            own = full[(full.cell == r.cell) & (full.carac <= r.origin)]
            gm = full[(full.group == r.group) & (full.carac <= r.origin)].groupby('carac').agg(c=('cycles', 'mean'), y=('y', 'mean'))
            for name, g in TRENDS.items():
                for scope, xs, ys in (('own', own.cycles.values, own.y.values), ('group', gm.c.values, gm.y.values)):
                    slope = np.polyfit(g(xs), ys, 1)[0] if len(xs) >= 2 else 0.0
                    rec[f'{scope}_{name}'] = float(itf(o.y + slope * (g(nk) - g(o.cycles))))
            out.append(rec)
    return pd.DataFrame(out)


def nmae(pred, true):
    return 100 * np.abs(pred - true).sum() / np.abs(true).sum()


if __name__ == '__main__':
    jobs = [(V, fit, p) for V in VOLTAGES for fit in FITS for p in PARAMS]
    R = pd.DataFrame([r for rr in Parallel(n_jobs=N_JOBS)(delayed(job)(*j) for j in jobs) for r in rr])
    R.to_csv(RESULTS / 's11_predictions.csv', index=False)
    M = ['hold', 'N', 'S', 'NS']
    S = R.groupby(['V', 'fit', 'horizon']).apply(
        lambda q: pd.Series({m: np.mean([nmae(g[m], g.true) for _, g in q.groupby('p')]) for m in M} | {'n_rows': len(q) // 6}),
        include_groups=False).reset_index()
    for m in ('N', 'S', 'NS'):
        S[f'skill_{m}'] = 1 - S[m] / S.hold
    S.to_csv(RESULTS / 's11_summary.csv', index=False)
    TR = trends(R); TM = [c for c in TR.columns if c.startswith(('own_', 'group_'))]
    TS = TR.groupby(['V', 'fit', 'horizon']).apply(
        lambda q: pd.Series({m: np.mean([nmae(g[m], g.true) for _, g in q.groupby('p')]) for m in ['hold'] + TM}), include_groups=False).reset_index()
    for m in TM:
        TS[f'skill_{m}'] = 1 - TS[m] / TS.hold
    TS.to_csv(RESULTS / 's11_trends.csv', index=False)
    print('trend baselines, best skill:', TS[[f'skill_{m}' for m in TM]].max().round(3).to_dict())
    R['span'] = np.where((R.origin < 9) & (R.target > 9), 'across the rest', 'within C2-C8')
    SR = R.groupby(['span', 'V', 'fit', 'horizon']).apply(
        lambda q: pd.Series({m: np.mean([nmae(g[m], g.true) for _, g in q.groupby('p')]) for m in M} | {'n_rows': len(q) // 6}),
        include_groups=False).reset_index()
    for m in ('N', 'S', 'NS'):
        SR[f'skill_{m}'] = 1 - SR[m] / SR.hold
    SR.to_csv(RESULTS / 's11_summary_rest.csv', index=False)
    pd.set_option('display.width', 220); print(S.round(3).to_string(index=False))
    print(SR.groupby('span')[['skill_N', 'skill_S', 'skill_NS']].agg(['min', 'max']).round(3).to_string())
