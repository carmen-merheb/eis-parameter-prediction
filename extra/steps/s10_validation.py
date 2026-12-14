"""Step 10 - uncertainty, model selection and reporting checks on the leave-one-cell-out results of step 5.

1. Nested model selection: for each held-out cell, the model (any of the nine of step 5) is chosen by an inner
   leave-one-cell-out over the other seven cells only (score: mean over the six parameters), then scored on the
   held-out cell. The headline error therefore never picks a model on the data it is scored on.
   Inner GPs use one seed (0) with 10 restarts.
2. Bootstrap over cells (2000 resamples of the 8 cells with replacement; all of a cell's rows move together):
   95 % intervals for every model's mean error, and for paired differences between models.
3. Per-cell errors.
4. Absolute errors of gamma1 and gamma2 (they are small numbers, ~0.03-0.3, so relative errors overstate them), and
   the mean over Rs, R1, Q1, Q2 only.
5. Interval coverage: share of held-out values inside the GP's 95 % predictive interval (in the modelled scale).

In : results/s05_predictions.csv (+ the step-5 design, rerun for the inner folds)
Out: results/s10_nested_selection.csv, s10_bootstrap.csv, s10_paired.csv, s10_per_cell.csv, s10_gamma_absolute.csv,
     s10_coverage.csv; inner predictions in results/cache_s10
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib')); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N_JOBS
from gp import gp_predict
from s05_benchmark import design, tables, X, XF, c1_rows, MODELS, GP_MODELS

CACHE = RESULTS / 'cache_s10'
N_BOOT = 2000
PAIRS = [('S', 'N'), ('NS', 'N'), ('S+first', 'N+first'), ('N', 'sibling'), ('N+first', 'sibling+first'),
         ('N+first', 'persist'), ('sibling+first', 'persist'), ('nested', 'sibling+first'), ('nested', 'persist')]


def inner_job(V, fit, p):
    path = CACHE / f'{V}_{fit}_{p}.csv'
    if path.exists():
        return pd.read_csv(path)
    T, I = tables(); D, y1, tf = design(V, fit, p, T, I)
    itf = np.exp if p in LOG_PARAMS else (lambda v: v)
    rows = []
    cells = sorted(D.cell.unique())
    for c in cells:
        for d in cells:
            if d == c:
                continue
            tr, te = D[~D.cell.isin([c, d])], D[D.cell == d]
            out = {'persist': np.full(len(te), y1[d])}
            sib = [q.sort_values('cycles') for _, q in tr[tr.group == te.group.iloc[0]].groupby('cell')]
            if sib:
                out['sibling'] = np.mean([np.interp(te.cycles, q.cycles, q.y) for q in sib], 0)
                out['sibling+first'] = y1[d] + np.mean([np.interp(te.cycles, q.cycles, q.y - q.y1) for q in sib], 0)
            else:                      # B7/B8 when the other is the outer cell: no sibling left
                out['sibling'] = out['sibling+first'] = np.full(len(te), np.nan)
            for k in X:
                out[k] = gp_predict(X[k](tr), tr.y.values, X[k](te), seeds=(0,))
                trf = tr if k != 'N' else pd.concat([tr, c1_rows(tr.cell.unique(), y1, tr)], ignore_index=True)
                out[f'{k}+first'] = y1[d] + gp_predict(XF[k](trf), (trf.y - trf.y1).values, XF[k](te), seeds=(0,))
            for i, r in enumerate(te.itertuples()):
                rows.append(dict(V=V, fit=fit, p=p, outer=c, cell=d, carac=r.carac, true=getattr(r, f'{p}_{fit}'),
                                 **{k: float(itf(v[i])) for k, v in out.items()}))
    R = pd.DataFrame(rows); CACHE.mkdir(exist_ok=True); R.to_csv(path, index=False)
    print('inner', V, fit, p, 'done', flush=True)
    return R


def nmae(pred, true):
    return 100 * np.abs(pred - true).sum() / np.abs(true).sum()


def mean_over_params(q, m):
    return np.mean([nmae(g[m], g.true) for _, g in q.groupby('p')])


if __name__ == '__main__':
    P = pd.read_csv(RESULTS / 's05_predictions.csv')
    jobs = [(V, fit, p) for V in VOLTAGES for fit in FITS for p in PARAMS]
    Inner = pd.concat(Parallel(n_jobs=N_JOBS)(delayed(inner_job)(*j) for j in jobs), ignore_index=True)

    # 1. nested selection
    sel, rows = [], []
    for (V, fit), q in Inner.groupby(['V', 'fit']):
        for c, g in q.groupby('outer'):
            score = {m: mean_over_params(g.dropna(subset=[m]), m) for m in MODELS}
            best = min(score, key=score.get); sel.append(dict(V=V, fit=fit, cell=c, selected=best))
            o = P[np.isclose(P.V, V) & (P.fit == fit) & (P.cell == c)].copy(); o['nested'] = o[best]; o['nested_model'] = best
            rows.append(o)
    P = pd.concat(rows, ignore_index=True); MODELS2 = MODELS + ['nested']
    S = pd.DataFrame(sel); S.to_csv(RESULTS / 's10_nested_selection.csv', index=False)

    # 2. bootstrap over cells
    rng = np.random.default_rng(0); boot_rows, pair_rows = [], []
    for (V, fit), q in P.groupby(['V', 'fit']):
        cells = np.array(sorted(q.cell.unique())); by = {c: q[q.cell == c] for c in cells}
        point = {m: mean_over_params(q, m) for m in MODELS2}
        B = []
        for _ in range(N_BOOT):
            qq = pd.concat([by[c] for c in rng.choice(cells, len(cells))])
            B.append({m: mean_over_params(qq, m) for m in MODELS2})
        B = pd.DataFrame(B)
        for m in MODELS2:
            boot_rows.append(dict(V=V, fit=fit, model=m, error=point[m], lo=B[m].quantile(0.025), hi=B[m].quantile(0.975)))
        percell = {m: np.array([mean_over_params(by[c], m) for c in cells]) for m in MODELS2}
        for a, b in PAIRS:
            d = B[a] - B[b]
            pair_rows.append(dict(V=V, fit=fit, a=a, b=b, diff=point[a] - point[b], lo=d.quantile(0.025), hi=d.quantile(0.975),
                                  cells_a_better=int((percell[a] < percell[b]).sum()), n_cells=len(cells)))
    pd.DataFrame(boot_rows).to_csv(RESULTS / 's10_bootstrap.csv', index=False)
    pd.DataFrame(pair_rows).to_csv(RESULTS / 's10_paired.csv', index=False)

    # 3. per cell
    pc = P.groupby(['V', 'fit', 'cell']).apply(lambda q: pd.Series({m: mean_over_params(q, m) for m in ['persist', 'sibling+first', 'N', 'N+first', 'S+first', 'nested']}),
                                               include_groups=False).reset_index()
    pc.to_csv(RESULTS / 's10_per_cell.csv', index=False)

    # 4. gamma in absolute terms; four-parameter mean
    g = P[P.p.isin(['gamma1', 'gamma2'])].groupby(['V', 'fit', 'p']).apply(
        lambda q: pd.Series({m: np.mean(np.abs(q[m] - q.true)) for m in MODELS2} | {'mean_true': q.true.mean()}), include_groups=False).reset_index()
    g.to_csv(RESULTS / 's10_gamma_absolute.csv', index=False)

    # 5. coverage
    cov = []
    for (V, fit, p), q in P.groupby(['V', 'fit', 'p']):
        for m in GP_MODELS:
            z = (q.true_t - q[f'{m}_t']) / q[f'{m}_sd']
            cov.append(dict(V=V, fit=fit, p=p, model=m, coverage95=float(np.mean(np.abs(z) <= 1.96)), n=len(q)))
    C = pd.DataFrame(cov); C.to_csv(RESULTS / 's10_coverage.csv', index=False)

    pd.set_option('display.width', 250)
    bt = pd.DataFrame(boot_rows)
    print('Mean error over six parameters with 95 % bootstrap interval:')
    print(bt.assign(s=bt.apply(lambda r: f'{r.error:.2f} [{r.lo:.2f}, {r.hi:.2f}]', axis=1)).pivot_table(index=['V', 'fit'], columns='model', values='s', aggfunc='first')[MODELS2].to_string())
    print('Selected models:', S.groupby(['V', 'fit']).selected.agg(lambda x: x.value_counts().to_dict()).to_dict())
    print(pd.DataFrame(pair_rows).round(2).to_string(index=False))
    print('Coverage of 95 % intervals:', C.groupby('model').coverage95.mean().round(3).to_dict())
    print('Four-parameter mean (Rs R1 Q1 Q2):')
    four = P[P.p.isin(['Rs', 'R1', 'Q1', 'Q2'])]
    print(four.groupby(['V', 'fit']).apply(lambda q: pd.Series({m: mean_over_params(q, m) for m in MODELS2}), include_groups=False).round(2).to_string())
