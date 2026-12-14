"""Step 12 - sensitivity of the leave-one-cell-out results to data choices (Section 6).

Every variant reruns the leave-one-cell-out test of step 5 for the models no ageing, sibling + first EIS, N, N + first,
S and S + first, with one GP seed (0, 10 restarts) - the reference is rerun with the same settings, so differences
come from the data choice only:
  reference    - as in step 5;
  keep_outlier - the spectra left out by the outlier rule (B8 C4 at 3.0 V, B8 C13 at 2.2 V) kept;
  with_C9      - C9 (right after the three-month rest) added, as training and test rows (B7's C9 files at 2.2 and
                 3.0 V are swapped in the export; lib/eis.py corrects this);
  late_N_only  - characterizations without cycling data before them (C11 for B1-B6, C10-C14 for B7-B8) added as
                 training and test rows for the models that need no cycling data (no ageing, sibling, N, N + first);
  count_xlsx   - B7-B8 cycle counts N taken from the test spreadsheet instead of the cycler (the sub-cycle windows of
                 B7-B8 always use the spreadsheet count, the scale of their per-cycle data).
Errors are given on all test rows of the variant and on the reference rows only.

In : results of steps 1-3, raw C9 spectra, per-cycle data
Out: results/s12_sensitivity.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib')); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import PARAMS, LOG_PARAMS, VOLTAGES, FITS, RESULTS, N_JOBS, GROUP
from eis import load, lab_fit, joint_fit, joint_seed, common_band
from gp import gp_predict, one_hot
from s02_eis_table import matlab_counts, spreadsheet_counts, cycles
from s03_subcycle_inputs import per_cycle, subcycle, WINDOW

MODELS = ['persist', 'sibling+first', 'N', 'N+first', 'S', 'S+first']
REF_CARAC = 3


def c9_rows():
    band = common_band(); mat, xls = matlab_counts(), spreadsheet_counts(); rows, inp = [], []
    for c in range(1, 9):
        for V in VOLTAGES:
            om, Z, _ = load(c, 9, V, band[V]); a = lab_fit(om, Z); b, _ = joint_fit(om, Z, a, joint_seed(c, 9, V))
            n, x, _ = cycles(c, 9, mat, xls)
            rows.append(dict(cell=c, carac=9, V=V, cycles=n, cycles_xlsx=x, use=True,
                             **{f'{p}_lab': v for p, v in zip(PARAMS, a)}, **{f'{p}_joint': v for p, v in zip(PARAMS, b)}))
        _, f = per_cycle(c); n = rows[-1]['cycles_xlsx'] if c >= 7 else rows[-1]['cycles']
        s = subcycle(f[(f.cycle_idx > n - WINDOW) & (f.cycle_idx <= n)], GROUP[c])
        if s:
            inp.append(dict(cell=c, group=GROUP[c], carac=9, C=s[2]))
    raw = RESULTS / 's03_inputs_subcycle_C9_raw.csv'   # C9 sub-cycle from the raw voltage, same rule as s03
    if raw.exists():
        inp = pd.read_csv(raw)[['cell', 'group', 'carac', 'C']].to_dict('records')
    return pd.DataFrame(rows), pd.DataFrame(inp)


def build(variant, T, I, V, fit, p, extra):
    tf = np.log if p in LOG_PARAMS else (lambda v: v)
    T = T.copy(); I = I[['cell', 'group', 'carac', 'C']].copy()
    if variant == 'keep_outlier':
        T['use'] = True
    if variant == 'with_C9':
        T = pd.concat([T, extra[0]], ignore_index=True); I = pd.concat([I, extra[1]], ignore_index=True)
    if variant == 'count_xlsx':
        T.loc[T.cell >= 7, 'cycles'] = T.loc[T.cell >= 7, 'cycles_xlsx']
    U = T[T.use & np.isclose(T.V, V)].copy(); U['group'] = U.cell.map(GROUP)
    D = U[U.carac > 1].merge(I[['cell', 'carac', 'C']], on=['cell', 'carac'], how='left' if variant == 'late_N_only' else 'inner')
    D['x'] = np.log(D.C); D['n'] = D.cycles / 1e5
    D['dx'] = D.x - D.cell.map(D[D.carac == REF_CARAC].set_index('cell').x)
    D['y'] = tf(D[f'{p}_{fit}']); y1 = tf(U[U.carac == 1].set_index('cell')[f'{p}_{fit}']); D['y1'] = D.cell.map(y1)
    D['ref_row'] = D.C.notna() & (D.carac != 9) & ~((D.cell == 8) & (D.carac == 4) & np.isclose(D.V, 3.0))
    return D, y1


def job(variant, V, fit, p, extra):
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv').drop(columns=['group']); I = pd.read_csv(RESULTS / 's03_inputs_subcycle.csv')
    D, y1 = build(variant, T, I, V, fit, p, extra); itf = np.exp if p in LOG_PARAMS else (lambda v: v)
    models = MODELS if variant != 'late_N_only' else ['persist', 'sibling+first', 'N', 'N+first']
    rows = []
    for c in sorted(D.cell.unique()):
        tr, te = D[D.cell != c], D[D.cell == c]
        out = {'persist': np.full(len(te), y1[c])}
        sib = [q.sort_values('cycles') for _, q in tr[tr.group == te.group.iloc[0]].groupby('cell')]
        out['sibling+first'] = y1[c] + np.mean([np.interp(te.cycles, q.cycles, q.y - q.y1) for q in sib], 0)
        oh = lambda d: one_hot(d.group)
        c1 = pd.DataFrame(dict(cell=tr.cell.unique(), n=0.0)); c1['group'] = c1.cell.map(GROUP); c1['y'] = c1.cell.map(y1); c1['y1'] = c1.y
        trf = pd.concat([tr, c1], ignore_index=True)
        out['N'] = gp_predict(np.c_[oh(tr), tr.n], tr.y.values, np.c_[oh(te), te.n], seeds=(0,))
        out['N+first'] = y1[c] + gp_predict(np.c_[oh(trf), trf.n], (trf.y - trf.y1).values, np.c_[oh(te), te.n], seeds=(0,))
        if 'S' in models:
            out['S'] = gp_predict(np.c_[oh(tr), tr.x], tr.y.values, np.c_[oh(te), te.x], seeds=(0,))
            out['S+first'] = y1[c] + gp_predict(np.c_[oh(tr), tr.dx, tr.x], (tr.y - tr.y1).values, np.c_[oh(te), te.dx, te.x], seeds=(0,))
        for i, r in enumerate(te.itertuples()):
            rows.append(dict(variant=variant, V=V, fit=fit, p=p, cell=c, carac=r.carac, ref_row=r.ref_row,
                             true=getattr(r, f'{p}_{fit}'), **{k: float(itf(v[i])) for k, v in out.items()}))
    print(variant, V, fit, p, 'done', flush=True)
    return rows


def nmae(pred, true):
    return 100 * np.abs(pred - true).sum() / np.abs(true).sum()


if __name__ == '__main__':
    extra = c9_rows()
    variants = ['reference', 'keep_outlier', 'with_C9', 'late_N_only', 'count_xlsx']
    jobs = [(v, V, fit, p) for v in variants for V in VOLTAGES for fit in FITS for p in PARAMS]
    R = pd.DataFrame([r for rr in Parallel(n_jobs=N_JOBS)(delayed(job)(*j, extra) for j in jobs) for r in rr])
    R.to_csv(RESULTS / 's12_sensitivity_predictions.csv', index=False)
    out = []
    for (v, V, fit), q in R.groupby(['variant', 'V', 'fit']):
        for rows_name, qq in (('all rows', q), ('reference rows', q[q.ref_row])):
            rec = dict(variant=v, V=V, fit=fit, rows=rows_name, n=len(qq) // 6)
            for m in MODELS:
                if m in qq and qq[m].notna().all():
                    rec[m] = np.mean([nmae(g[m], g.true) for _, g in qq.groupby('p')])
            out.append(rec)
    S = pd.DataFrame(out); S.to_csv(RESULTS / 's12_sensitivity.csv', index=False)
    pd.set_option('display.width', 220); print(S.round(2).to_string(index=False))
