"""Step 8 - fitting the circuit directly to the cycling data, with no training (Section 5-D, second paragraph).

Measured features, per characterization: the 1000 valid cycles before it (C1: the first 1000 cycles), native grid:
  capacitance  = (median charge_Ctd + median discharge_Ctd) / 2      (from the slope of the voltage ramps)
  resistance   = median charge_to_discharge_Rproxy                    (voltage jump at the current reversal)
  bend         = (median discharge curvature - median charge curvature) / 2
  half-cycle   = mean of (charge + discharge duration) / 2;  logging interval = the cycles' sample interval.
Extraction: Rs + R1, Q2 and gamma2 are adjusted until the simulated features (lib/cycling_sim.py: the circuit run
through the same +/-100 A cycling, sampled like the logger, same feature code) match the measured ones. The Rs/R1
split, Q1 and gamma1 cannot be seen at this logging rate and are held at the other cells' first-EIS median (2.2 V).
'Extracted + first EIS': the cell's first EIS times the extracted change since its C1 window (gamma2: plus the change).
Compared with the cell's measured EIS at 2.2 V, lab and joint fits, on the 62 characterizations of step 5, and with the
trained models of step 5 (cycle count, cycle count + first EIS).

In : inputs/per_cycle, results/s02_eis_parameters.csv, results/s05_predictions.csv
Out: results/s08_cycling_extraction_rows.csv, results/s08_cycling_extraction_summary.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from scipy.optimize import least_squares
from config import PER_CYCLE, GROUP, RESULTS, N_JOBS
from cycling_sim import features

WINDOW = 1000


def measured_features(cell, T):
    f = pd.read_parquet(PER_CYCLE / f'cycle_features_B{cell}_native.parquet'); f = f[f.feature_valid]
    rows = []
    for k in sorted(T[T.cell == cell].carac.unique()):
        r = T[(T.cell == cell) & (T.carac == k)].iloc[0]
        n = float(r.cycles_xlsx if cell >= 7 else r.cycles)
        w = f[f.cycle_idx <= WINDOW] if k == 1 else f[(f.cycle_idx > n - WINDOW) & (f.cycle_idx <= n)]
        if len(w) < 100:
            continue
        rows.append(dict(cell=cell, carac=int(k), cycles_used=f'{int(w.cycle_idx.min())}-{int(w.cycle_idx.max())}', n_cycles=len(w),
                         half_cycle_s=float(((w.charge_duration_s + w.discharge_duration_s) / 2).mean()),
                         dt_s=float(np.round(w._native_dt_min_s.median(), 2)),
                         cap_F=(w.charge_Ctd_F.median() + w.discharge_Ctd_F.median()) / 2,
                         R_ohm=w.charge_to_discharge_Rproxy_Ohm.median(),
                         bend_V_s2=(w.discharge_curvature_V_per_s2.median() - w.charge_curvature_V_per_s2.median()) / 2))
    return rows


def extract(row, fixed):
    split, Q1, g1, RR0, Q20, g20 = fixed
    target = np.array([row['cap_F'], row['R_ohm'], row['bend_V_s2']])
    par = lambda x: [np.exp(x[0]) * split, np.exp(x[0]) * (1 - split), Q1, g1, np.exp(x[1]), x[2]]
    res = lambda x: features(par(x), row['half_cycle_s'], row['dt_s']) / target - 1
    s = least_squares(res, [np.log(RR0), np.log(Q20), g20], bounds=([np.log(1e-4), np.log(500), 0], [np.log(5e-3), np.log(1e4), 0.3]),
                      x_scale=[0.1, 0.1, 0.01], diff_step=1e-4)
    return dict(row, RsR1_extracted=float(np.exp(s.x[0])), Q2_extracted=float(np.exp(s.x[1])),
                gamma2_extracted=float(s.x[2]), feature_mismatch_pct=float(100 * np.max(np.abs(s.fun))))


def nmae(pred, true):
    return 100 * np.mean(np.abs(pred - true)) / np.mean(np.abs(true))


if __name__ == '__main__':
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv'); T2 = T[np.isclose(T.V, 2.2)]
    feats = [r for c in range(1, 9) for r in measured_features(c, T)]
    first = T2[T2.carac == 1].set_index('cell')
    jobs = []
    for fit in ('lab', 'joint'):
        for r in feats:
            o = first.drop(r['cell'])
            RR = o[f'Rs_{fit}'] + o[f'R1_{fit}']
            fixed = (float(np.median(o[f'Rs_{fit}'] / RR)), float(np.median(o[f'Q1_{fit}'])), float(np.median(o[f'gamma1_{fit}'])),
                     float(np.median(RR)), float(np.median(o[f'Q2_{fit}'])), float(np.median(o[f'gamma2_{fit}'])))
            jobs.append((fit, r, fixed))
    out = Parallel(n_jobs=N_JOBS)(delayed(extract)(r, fx) for _, r, fx in jobs)
    E = pd.DataFrame(out); E['fit'] = [j[0] for j in jobs]
    # anchor to the first EIS and attach the measured EIS values
    rows = []
    for fit, q in E.groupby('fit'):
        for r in q.itertuples():
            m = T2[(T2.cell == r.cell) & (T2.carac == r.carac)].iloc[0]; f1 = first.loc[r.cell]
            c1 = q[(q.cell == r.cell) & (q.carac == 1)].iloc[0]
            rows.append(dict(r._asdict(), group=GROUP[r.cell],
                             RsR1_measured=m[f'Rs_{fit}'] + m[f'R1_{fit}'], Q2_measured=m[f'Q2_{fit}'], gamma2_measured=m[f'gamma2_{fit}'],
                             RsR1_anchored=(f1[f'Rs_{fit}'] + f1[f'R1_{fit}']) * r.RsR1_extracted / c1.RsR1_extracted,
                             Q2_anchored=f1[f'Q2_{fit}'] * r.Q2_extracted / c1.Q2_extracted,
                             gamma2_anchored=f1[f'gamma2_{fit}'] + r.gamma2_extracted - c1.gamma2_extracted))
    R = pd.DataFrame(rows).drop(columns=['Index'])
    R.to_csv(RESULTS / 's08_cycling_extraction_rows.csv', index=False)

    # compare on the 62 characterizations of step 5, with the trained models of step 5
    B = pd.read_csv(RESULTS / 's05_predictions.csv'); B = B[np.isclose(B.V, 2.2)]
    S = []
    for fit in ('lab', 'joint'):
        b = B[B.fit == fit].pivot_table(index=['cell', 'carac'], columns='p', values=['N', 'N+first']).reset_index()
        b.columns = ['_'.join(x).strip('_') for x in b.columns]
        q = R[(R.fit == fit)].merge(b, on=['cell', 'carac'])
        model = {'N': lambda q, p: q[f'N_{p}'] if p != 'RsR1' else q.N_Rs + q.N_R1,
                 'N+first': lambda q, p: q[f'N+first_{p}'] if p != 'RsR1' else q['N+first_Rs'] + q['N+first_R1']}
        for p in ('RsR1', 'Q2', 'gamma2'):
            S.append(dict(fit=fit, parameter=p, n=len(q),
                          extracted=nmae(q[f'{p}_extracted'], q[f'{p}_measured']),
                          extracted_plus_first_EIS=nmae(q[f'{p}_anchored'], q[f'{p}_measured']),
                          model_cycle_count=nmae(model['N'](q, p), q[f'{p}_measured']),
                          model_cycle_count_plus_first_EIS=nmae(model['N+first'](q, p), q[f'{p}_measured'])))
    S = pd.DataFrame(S); S.to_csv(RESULTS / 's08_cycling_extraction_summary.csv', index=False)
    print('mean absolute error at 2.2 V (% of mean), 62 characterizations:'); print(S.round(1).to_string(index=False))
    print(f'largest feature mismatch after extraction: {R.feature_mismatch_pct.max():.2f} %')
