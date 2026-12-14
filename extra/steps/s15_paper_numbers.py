"""Step 15 - every number quoted in the paper, recomputed from the result files, next to the value in the paper.

Out: results/paper_numbers.md   (Item | paper | recomputed | same?)
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import json
import numpy as np, pandas as pd
from config import PARAMS, RESULTS

R = lambda name: pd.read_csv(RESULTS / name)
rows, section = [], ['']


def rng(a, b, d=1):
    a, b = round(float(a), d), round(float(b), d)
    return f'{a:.{d}f}' if a == b else f'{a:.{d}f}–{b:.{d}f}'


def add(item, paper, value, rounded=False):
    same = paper.replace(' ', '') == value.replace(' ', '')
    rows.append((section[0], item, paper, value, 'yes' if same else 'yes (rounded in the text)' if rounded else 'CHECK'))


def sec(name):
    section[0] = name


# ------------------------------------------------------------------ data and fits
F = R('s02_eis_parameters.csv'); O = R('s01_eis_fits_ownband.csv'); C = R('s03_cycling_summary.csv')
band = json.loads((RESULTS / 's01_common_band.json').read_text())
sec('II. Data')
add('Characterizations / spectra / left out', '86 / 258 / 5', f'{F.groupby(["cell", "carac"]).ngroups} / {len(F)} / {(~F.use).sum()}')
add('Outliers', 'B4 C11 at 2.2 V, B4 C11 at 3.0 V, B4 C11 at 3.8 V, B8 C4 at 3.0 V, B8 C13 at 2.2 V', ', '.join(f'B{int(c)} C{int(k)} at {V:.1f} V' for c, k, V in O[O.outlier][['cell', 'carac', 'V']].values))
add('Cycles logged per cell, F1/F2', 'about 29,000', f'{C[C.group != "F3"].cycles_logged.min():,}', True)
add('Half-cycle before / after cycle 3141 (s)', 'about 13 / about 10',
    f'{C[C.group != "F3"].half_cycle_before_3141_s.median():.1f} / {C[C.group != "F3"].half_cycle_after_3141_s.median():.1f}', True)
sec('III. Extraction')
st = O.groupby('V').f_start_Hz.agg(['min', 'max'])
add('Own capacitive part starts at (Hz), 2.2 / 3.0 / 3.8 V', '54–211 / 33–107 / 19–68',
    ' / '.join(rng(st.loc[V, 'min'], st.loc[V, 'max'], 0) for V in (2.2, 3.0, 3.8)))
add('Common band upper frequency (Hz)', '54 / 33 / 19', ' / '.join(f'{band[str(V)]:.0f}' for V in (2.2, 3.0, 3.8)))
E = R('s01_band_effect.csv'); e = E[(E.fit == 'lab') & E.parameter.isin(['R1', 'Q1', 'gamma1'])].median_abs_change_pct
add('Own band -> common band, lab R1 Q1 γ1 (median, %)', '1.2–10.4', rng(e.min(), e.max()))
e = E[(E.fit == 'joint') & E.parameter.isin(['R1', 'Q1', 'gamma1'])].median_abs_change_pct
add('Own band -> common band, joint R1 Q1 γ1 (median, %)', '0.3–2.1', rng(e.min(), e.max()))
LT = R('s01_lab_vs_tight.csv'); add('MATLAB-like vs tight lab fit, max difference (%)', '0.6', f'{LT.max_abs_diff_pct.max():.1f}')
U = F[F.use]; S01 = R('s01_eis_fits.csv').merge(F[['cell', 'carac', 'V', 'use']]); S01 = S01[S01.use]
add('Median relative residual lab / joint (%)', '0.75 / 0.42', f'{S01.residual_lab_pct.median():.2f} / {S01.residual_joint_pct.median():.2f}')
Q = R('s02_fit_quality.csv'); four = Q[Q.parameter.isin(['R1', 'Q1', 'gamma1', 'gamma2'])].median_lab_joint_difference_pct
add('Lab vs joint, R1 Q1 γ1 γ2 (median, %)', '6–36', rng(four.min(), four.max(), 0))
sec('III-C. Repeatability (Table II)')
sg = pd.read_csv(RESULTS / 's04_sigma.csv', index_col=0)
add('Repeated pairs: number, band (Hz), sigma (%)', '5280, 1044–79602, 0.164', f'{int(sg.n_pairs.iloc[0])}, {sg.pairs_band_Hz.iloc[0].replace("-", "–")}, {100 * sg.pairs.iloc[0]:.3f}')
add('KK sigma, 10 elements (%)', '0.19–0.36', rng(100 * sg.kk10.min(), 100 * sg.kk10.max(), 2))
add('KK sigma, 8-12 elements (%)', '0.17–0.38', rng(100 * sg[['kk8', 'kk12']].min().min(), 100 * sg[['kk8', 'kk12']].max().max(), 2))
add('Joint residual sigma (%)', '0.47–0.58', rng(100 * sg.joint.min(), 100 * sg.joint.max(), 2))
N = R('s04_noise_floor.csv'); N = N[N.stat == 'mean_abs_dev'].set_index(['level', 'fit'])
G = R('s04_trajectory_scatter.csv').groupby(['fit', 'parameter']).scatter_pct.median().unstack()[PARAMS]
fmt = lambda v: f'{v:.2f}' if v < 1 else f'{v:.1f}'
for fit in ('lab', 'joint'):
    add(f'{fit}: refit spread, KK noise', {'lab': '0.16 5.6 7.3 8.1 0.68 6.5', 'joint': '0.10 1.2 1.3 1.7 0.23 3.0'}[fit], ' '.join(fmt(N.loc[('KK', fit), p]) for p in PARAMS))
    add(f'{fit}: refit spread, joint-residual noise', {'lab': '0.29 12.2 15.3 17.4 1.4 15.5', 'joint': '0.19 2.2 2.4 3.5 0.45 5.7'}[fit], ' '.join(fmt(N.loc[('joint residual', fit), p]) for p in PARAMS))
    add(f'{fit}: trajectory scatter', {'lab': '1.1 1.9 1.6 3.1 0.80 2.1', 'joint': '1.1 2.0 0.88 1.9 0.75 2.6'}[fit], ' '.join(fmt(G.loc[fit, p]) for p in PARAMS))

# ------------------------------------------------------------------ leave-one-cell-out
sec('V-A. Leave one cell out (Table III)')
B = R('s10_bootstrap.csv')
cell = lambda V, fit, m: B[np.isclose(B.V, V) & (B.fit == fit) & (B.model == m)].iloc[0]
cols = ['persist', 'sibling+first', 'N', 'S', 'N+first', 'S+first', 'nested']
draft3 = {(2.2, 'lab'): '4.09 2.74 2.63 2.79 2.58 2.86 2.90', (2.2, 'joint'): '4.91 2.30 3.30 3.45 2.36 3.06 2.32',
          (3.0, 'lab'): '6.00 2.54 2.45 2.88 2.77 2.81 2.23', (3.0, 'joint'): '4.44 2.11 2.39 2.61 2.12 2.38 2.18',
          (3.8, 'lab'): '3.78 3.69 2.66 2.65 3.30 3.57 2.83', (3.8, 'joint'): '3.02 1.57 2.17 2.22 1.56 1.73 1.62'}
for (V, fit), d in draft3.items():
    add(f'{V} V {fit}: ' + ', '.join(cols), d, ' '.join(f'{cell(V, fit, m).error:.2f}' for m in cols))
nest = B[B.model == 'nested']
add('Nested selection: error range (%)', '1.6–2.9', rng(nest.error.min(), nest.error.max()))
pers = B[B.model == 'persist'].set_index(['V', 'fit']).error; gain = 100 * (1 - nest.set_index(['V', 'fit']).error / pers)
add('Nested below no ageing (%)', '25–63', rng(gain.min(), gain.max(), 0))
P = R('s10_paired.csv')
d = P[(P.a == 'nested') & (P.b == 'sibling+first')]
add('Nested minus sibling+first (points)', '−0.86 to +0.16', f'{d["diff"].min():+.2f} to {d["diff"].max():+.2f}'.replace('-', '−'))
d = P[(P.a == 'N+first') & (P.b == 'sibling+first') & (P.fit == 'joint')]
add('Joint: N+first minus sibling+first (points)', '−0.00 to +0.06', f'{d["diff"].min():+.2f} to {d["diff"].max():+.2f}'.replace('-', '−'), True)
add('Joint: interval of that difference contains 0 at all voltages', 'yes', 'yes' if ((d.lo <= 0) & (d.hi >= 0)).all() else 'no')
d = P[(P.a == 'S') & (P.b == 'N')]
add('S minus N (points)', '−0.01 to +0.43', f'{d["diff"].min():+.2f} to {d["diff"].max():+.2f}'.replace('-', '−'))
bs = B[B.model.isin(['sibling', 'sibling+first'])].groupby(['V', 'fit']).error.min() - nest.set_index(['V', 'fit']).error
add('Best sibling baseline minus nested (points)', '−0.16 to +0.02', f'{bs.min():+.2f} to {bs.max():+.2f}'.replace('-', '−'))
SEL = R('s10_nested_selection.csv'); share = SEL.selected.str.startswith('sibling').mean()
add('Folds where nested selection picks a sibling baseline (%)', '50', f'{100 * share:.0f}')
CV = R('s10_coverage.csv'); add('95 % interval coverage, GP models (%)', '85–89', rng(100 * CV.groupby('model').coverage95.mean().min(), 100 * CV.groupby('model').coverage95.mean().max(), 0))
GA = R('s10_gamma_absolute.csv')
add('γ2 absolute error, nested (×10⁻³)', '0.6–1.4', rng(1e3 * GA[GA.p == 'gamma2'].nested.min(), 1e3 * GA[GA.p == 'gamma2'].nested.max()))
add('γ1 absolute error, nested (×10⁻³)', '3.6–15', rng(1e3 * GA[GA.p == 'gamma1'].nested.min(), 1e3 * GA[GA.p == 'gamma1'].nested.max(), 0), True)
PC = R('s10_per_cell.csv'); pj = PC[PC.fit == 'joint']
add('Joint, nested: B7-B8 vs B1-B6 mean error (%)', '2.9 / 1.8', f'{pj[pj.cell >= 7].nested.mean():.1f} / {pj[pj.cell < 7].nested.mean():.1f}')

G2 = R('s04_trajectory_scatter.csv').groupby(['fit', 'parameter']).scatter_pct.median()
A5 = R('s05_summary.csv').groupby(['fit', 'p'])[['N', 'S', 'NS', 'N+first', 'S+first', 'NS+first', 'sibling', 'sibling+first']].mean().min(axis=1)
ratio = A5 / G2.rename_axis(['fit', 'p'])
add('Best error per parameter / scatter around trend', '1.0–1.3', rng(ratio.min(), ratio.max()))
sec('V-B. Time forward (Table IV)')
TF = {(2.2, 'lab'): '2.64 3.44; -0.14 -0.17; +0.00 -0.01', (2.2, 'joint'): '2.62 4.41; -0.22 -0.13; -0.06 -0.04',
      (3.0, 'lab'): '2.85 3.79; -0.56 -0.34; -0.17 -0.07', (3.0, 'joint'): '2.13 2.82; -0.30 -0.28; -0.07 -0.03',
      (3.8, 'lab'): '2.05 3.24; -0.17 -0.15; -0.03 -0.05', (3.8, 'joint'): '1.46 2.69; -0.57 -0.26; -0.14 -0.05'}
T11 = R('s11_summary.csv')
h1, h3 = T11[T11.horizon == 1].hold, T11[T11.horizon == 3].hold
add('Hold error h=1 / h=3 (%)', '1.5–2.9 / 2.7–4.4', f'{rng(h1.min(), h1.max())} / {rng(h3.min(), h3.max())}')
for V in (2.2, 3.0, 3.8):
    for fit in ('lab', 'joint'):
        q = T11[np.isclose(T11.V, V) & (T11.fit == fit)].set_index('horizon')
        add(f'{V} V {fit}: hold h1 h3; skill N, S at h1, h3', TF[(V, fit)], f'{q.hold[1]:.2f} {q.hold[3]:.2f}; {q.skill_N[1]:+.2f} {q.skill_N[3]:+.2f}; {q.skill_S[1]:+.2f} {q.skill_S[3]:+.2f}')
SR = R('s11_summary_rest.csv')
for span in ('within C2-C8', 'across the rest'):
    q = SR[SR.span == span]
    add(f'Skill {span}: N; S (range)', {'within C2-C8': '-0.54–-0.09; -0.22–0.00', 'across the rest': '-0.97–-0.06; -0.13–0.06'}[span], f'{rng(q.skill_N.min(), q.skill_N.max(), 2)}; {rng(q.skill_S.min(), q.skill_S.max(), 2)}')
TS = R('s11_trends.csv'); add('Trend baselines: best skill (any trend, voltage, fit, horizon)', '0.02', f'{TS[[c for c in TS.columns if c.startswith("skill_")]].max().max():.2f}')
add('Skill range, all models and horizons', '−0.57 to +0.00', f'{T11[["skill_N", "skill_S", "skill_NS"]].min().min():+.2f} to {T11[["skill_N", "skill_S", "skill_NS"]].max().max():+.2f}'.replace('-', '−'))

sec('V-C. Capacitance (Table V)')
K = R('s06_capacitance_summary.csv'); ka = K[K.rows == 'all cells'].set_index('source')
add('Mean measured (F)', '3682', f'{ka.mean_measured_F.iloc[0]:.0f}')
for m, d in (('persist', '148 143 159'), ('sibling+first', '30 35 28'), ('N', '41 44 38'), ('N+first', '35 36 30'), ('S+first', '52 55 49')):
    add(f'{m}: lab, joint, direct', d, ' '.join(f'{ka.loc[s, m]:.0f}' for s in ('lab', 'joint', 'direct')))
add('Circuit fit itself, lab / joint (F)', '12 / 20', f'{ka.loc["lab", "fit_MAE_F"]:.0f} / {ka.loc["joint", "fit_MAE_F"]:.0f}')

sec('V-D. Cycling data')
L = R('s07_logging_rate.csv'); Lc = L.groupby(['cell', 'dt_s'])[PARAMS].median().reset_index().groupby('dt_s')[PARAMS].median()
CR = R('s07_crb.csv').groupby('dt_s')[PARAMS].median()
add('500 ms recovered: R1, Q1, γ1 (median, %)', '82 344 94', ' '.join(f'{Lc.loc[0.5, p]:.0f}' for p in ('R1', 'Q1', 'gamma1')))
add('500 ms CRB: R1, Q1, γ1 (median, %)', '1991 3552 842', ' '.join(f'{CR.loc[0.5, p]:.0f}' for p in ('R1', 'Q1', 'gamma1')))
add('10 ms recovered: worst median (%)', '6.0', f'{Lc.loc[0.01].max():.1f}')
add('10 ms CRB: worst median (%)', '7.5', f'{CR.loc[0.01].max():.1f}')
X8 = R('s08_cycling_extraction_summary.csv').set_index(['fit', 'parameter']).loc['lab'].loc[['RsR1', 'Q2', 'gamma2']]
add('Direct extraction lab (%)', '11.2 6.6 22.8', ' '.join(f'{v:.1f}' for v in X8.extracted))
add('+ first EIS (%)', '3.9 3.6 17.0', ' '.join(f'{v:.1f}' for v in X8.extracted_plus_first_EIS))
add('GP cycle count + first EIS (%)', '1.2 0.6 3.7', ' '.join(f'{v:.1f}' for v in X8.model_cycle_count_plus_first_EIS))

sec('V-E. 25 °C')
Cn = R('s09_consistency.csv'); Cn = Cn[(Cn.band == 'our band') & (Cn.fit == 'lab')].set_index('step')
add('C0 vs EIS: 10 A at 2.2 / 3.8 / 3.0 V (% RMS)', '0.9 / 1.9 / 4.0', f'{Cn.loc[7].rms_error_pct:.1f} / {Cn.loc[9].rms_error_pct:.1f} / {Cn.loc[2].rms_error_pct:.1f}')
add('100 A and 66.7 A steps (% RMS)', '3.2–3.5', rng(Cn.loc[[11, 14]].rms_error_pct.min(), Cn.loc[[11, 14]].rms_error_pct.max()))
D9 = R('s09_n23_vs_40C.csv')
add('N2-3: Rs+R1 higher (%)', '12–20', rng(D9[D9.parameter == 'Rs+R1'].difference_pct.min(), D9[D9.parameter == 'Rs+R1'].difference_pct.max(), 0))
add('N2-3: Q2 lower (%)', '1–4', rng(-D9[D9.parameter == 'Q2'].difference_pct.max(), -D9[D9.parameter == 'Q2'].difference_pct.min(), 0))
Tn = R('s09_transfer_N13.csv')
for q in ('C', 'R'):
    t = Tn[Tn.quantity == q]
    add(f'N1-3 {q}: corrected / uncorrected (%)', {'C': '0.2–0.3 / 3.4–7.4', 'R': '3.7–4.0 / 12.8–18.6'}[q],
        f'{rng(t.error_corrected_pct.min(), t.error_corrected_pct.max())} / {rng(t.error_uncorrected_pct.min(), t.error_uncorrected_pct.max())}')

sec('VI. Robustness')
S12 = R('s12_sensitivity.csv'); ref = S12[(S12.variant == 'reference') & (S12.rows == 'reference rows')].set_index(['V', 'fit'])
for v in ('keep_outlier', 'with_C9', 'count_xlsx', 'late_N_only'):
    q = S12[(S12.variant == v) & (S12.rows == 'reference rows')].set_index(['V', 'fit'])
    ms = [m for m in ('sibling+first', 'N', 'N+first', 'S', 'S+first') if m in q and q[m].notna().all()]
    diff = (q[ms] - ref[ms]).abs().max().max()
    add(f'{v}: largest change on the reference rows (points)', {'keep_outlier': '0.14', 'with_C9': '0.24', 'count_xlsx': '0.01', 'late_N_only': '0.09'}[v], f'{diff:.2f}')
Z = R('s13_seed_sensitivity.csv').groupby('setting').error_pct.agg(lambda x: x.max() - x.min())
for s_, v in Z.items():
    add(f'Seed range, {s_} (points)', {'A': '0.16', 'B': '0.11', 'C': '0.07', 'D': '0.08'}[s_[0]], f'{v:.2f}')

out = ['# Every number in the paper, recomputed', '', 'Generated by steps/s15_paper_numbers.py from the files in results/. '
       '"CHECK" means the recomputed value differs from the paper as written (rounding or wording included); '
       'an empty "paper" cell means the value is reported in a table or figure rather than quoted in the text.', '']
cur = None
for s, item, d, v, ok in rows:
    if s != cur:
        out += ['', f'## {s}', '', '| Item | Paper | Recomputed | Same |', '|---|---|---|---|']; cur = s
    out.append(f'| {item} | {d} | {v} | {ok if d else "-"} |')
(RESULTS / 'paper_numbers.md').write_text('\n'.join(out) + '\n')
print('\n'.join(out))
