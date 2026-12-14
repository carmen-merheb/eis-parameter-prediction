"""Step 24 - every number quoted in the paper, recomputed from the results of the earlier steps.

Writes results/paper_numbers.md: one line per number, with the value as printed in the paper, the value recomputed
here (rounded the same way) and 'ok' when the two agree. Also writes results/paper_tables.tex with the rows of the
results tables (comparison, paired, forecast, aging), so they can be pasted or compared with main.tex.

Needs the outputs of steps 1-5, 7, 9, 16, 18-23 (and, for the two logging statistics, stage 0b's per-cycle file).
"""
import sys, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import RESULTS, INPUTS, PARAMS, VOLTAGES

R = lambda f: pd.read_csv(RESULTS / f)
LINES, N_OK = [], [0, 0]


def rng(a, d=1, signed=False):
    a = np.asarray(a, float); lo, hi = np.nanmin(a), np.nanmax(a)
    f = (lambda x: f'{x:+.{d}f}') if signed else (lambda x: f'{x:.{d}f}')
    return f'{f(lo)}–{f(hi)}'


def chk(section, what, paper, value):
    ok = str(paper).replace('$', '').replace(' ', '') == str(value).replace(' ', '')
    N_OK[0] += ok; N_OK[1] += 1
    LINES.append(f'| {section} | {what} | {paper} | {value} | {"ok" if ok else "CHECK"} |')


def section(title):
    LINES.append(f'| **{title}** | | | | |')


if __name__ == '__main__':
    T = R('s02_eis_parameters.csv'); T40 = T[T.carac != 9]
    use = T40[T40.use]

    # ---------------------------------------------------------------- III-A selection of spectra
    section('III-A Spectra')
    chk('III-A', 'characterizations after removing C9', '86', str(len(T40[['cell', 'carac']].drop_duplicates())))
    chk('III-A', 'spectra before screening', '258', str(len(T40)))
    chk('III-A', 'spectra removed by the two rules', '5', str(int((~T40.use).sum())))

    # ---------------------------------------------------------------- III-B circuit and bands
    section('III-B Bands')
    O = R('s01_eis_fits_ownband.csv'); O = O.merge(T40[['cell', 'carac', 'V', 'use']], on=['cell', 'carac', 'V'])
    for V, txt in zip(VOLTAGES, ['54–211', '33–107', '19–68']):
        chk('III-B', f'upper limit of the capacitive region at {V} V (Hz)', txt, rng(O[np.isclose(O.V, V)].f_start_Hz, 0))  # all 258 spectra, before screening
    band = json.load(open(RESULTS / 's01_common_band.json'))
    chk('III-B', 'common band tops (Hz)', '54, 33, 19', ', '.join(f'{float(band[k]):.0f}' for k in ('2.2', '3.0', '3.8')))
    B = R('s01_band_effect.csv'); B = B[B.parameter.isin(['R1', 'Q1', 'gamma1'])]
    chk('III-B', 'band shift of R1, Q1, gamma1, lab fit (%)', '1.2–10.4', rng(B[B.fit == 'lab'].median_abs_change_pct))
    chk('III-B', 'band shift of R1, Q1, gamma1, joint fit (%)', '0.3–2.1', rng(B[B.fit == 'joint'].median_abs_change_pct))

    # ---------------------------------------------------------------- III-C fits
    section('III-C Fits')
    chk('III-C', 'tighter tolerance changed parameters by at most (%)', '0.6', f"{R('s01_lab_vs_tight.csv').max_abs_diff_pct.max():.1f}")
    F = R('s01_eis_fits.csv').merge(use[['cell', 'carac', 'V']], on=['cell', 'carac', 'V'])
    chk('III-C', 'median residual, lab fit (%)', '0.75', f'{F.residual_lab_pct.median():.2f}')
    chk('III-C', 'median residual, joint fit (%)', '0.42', f'{F.residual_joint_pct.median():.2f}')
    Q = R('s02_fit_quality.csv')
    chk('III-C', 'median lab-joint differences, R1 Q1 gamma1 gamma2 (%)', '6–36',
        rng(Q[Q.parameter.isin(['R1', 'Q1', 'gamma1', 'gamma2'])].median_lab_joint_difference_pct, 0))

    # ---------------------------------------------------------------- III-D noise
    section('III-D Noise')
    S = R('s04_sigma.csv')
    chk('III-D', 'duplicate pairs', '5280', str(int(S.n_pairs.iloc[0])))
    chk('III-D', 'pair noise (%)', '0.164', f'{100 * S.pairs.iloc[0]:.3f}')
    chk('III-D', 'KK noise, 10 elements, 2.2/3.0/3.8 V (%)', '0.26, 0.36, 0.19', ', '.join(f'{100 * x:.2f}' for x in S.kk10))
    chk('III-D', 'KK noise, 8-12 elements (%)', '0.17–0.38', rng(100 * S[['kk8', 'kk10', 'kk12']].values, 2))
    chk('III-D', 'joint-fit residual (%)', '0.47–0.58', rng(100 * S.joint, 2))
    N = R('s04_noise_floor.csv'); N = N[N.stat == 'mean_abs_dev']
    TS = R('s04_trajectory_scatter.csv').groupby(['fit', 'parameter']).scatter_pct.median().unstack()[PARAMS]
    LINES.append('\nTable noise (recomputed, same layout as the paper):\n')
    LINES.append('| Fit | Measure | ' + ' | '.join(PARAMS) + ' |\n|---|---|' + '---|' * 6)
    for fit in ('lab', 'joint'):
        for lev, name in (('KK', 'Refit, KK sigma'), ('joint residual', 'Refit, resid. sigma')):
            r = N[(N.level == lev) & (N.fit == fit)].iloc[0]
            LINES.append(f'| {fit} | {name} | ' + ' | '.join(f'{r[p]:.2g}' if r[p] < 1 else f'{r[p]:.1f}' for p in PARAMS) + ' |')
        LINES.append(f'| {fit} | Trend scatter | ' + ' | '.join(f'{TS.loc[fit, p]:.2g}' for p in PARAMS) + ' |')
    LINES.append('\n| Section | Quantity | Paper | Recomputed | |\n|---|---|---|---|---|')
    lk = N[(N.level == 'KK') & (N.fit == 'lab')].iloc[0]
    chk('III-D', 'KK refit spread of R1, Q1, gamma1, lab (%)', '5.6–8.1', rng([lk.R1, lk.Q1, lk.gamma1]))
    chk('III-D', 'trend scatter of R1, Q1, gamma1, lab (%)', '1.6–3.1', rng(TS.loc['lab', ['R1', 'Q1', 'gamma1']]))
    chk('III-D', 'trend scatter, all parameters and fits (%)', '0.8–3.1', rng(TS.values))
    chk('III-D', 'trend scatter of Rs, both fits (%)', '1.1, 1.1', f"{TS.loc['lab', 'Rs']:.1f}, {TS.loc['joint', 'Rs']:.1f}")

    # ---------------------------------------------------------------- III-E identifiability
    section('III-E R1')
    I = R('s18_R1_identifiability_40C.csv').groupby('V').median()
    chk('III-E', 'median residual at the joint R1, 2.2/3.0/3.8 V (%)', '0.42, 0.47, 0.41', ', '.join(f'{x:.2f}' for x in I.residual_free_pct))
    chk('III-E', 'with R1 halved (%)', '1.67, 2.38, 2.54', ', '.join(f'{x:.2f}' for x in I['residual_R1x0.5_pct']))
    chk('III-E', 'with R1 doubled (%)', '0.77, 1.46, 1.62', ', '.join(f'{x:.2f}' for x in I['residual_R1x2.0_pct']))
    TC = R('s18_temperature_correction.csv'); tc = TC[(TC.param == 'R1') & (TC.fit == 'joint') & np.isclose(TC.V, 2.2)].iloc[0]
    chk('III-E', 'N2-3 2.2 V: R1 range fitting equally (mOhm)', '0.55–1.2', f'{tc.R1_fits_equally_from_mOhm:.2f}–{tc.R1_fits_equally_to_mOhm:.1f}')

    # ---------------------------------------------------------------- III-F aging
    section('III-F Aging')
    A = R('s23_param_change_C1_to_last.csv')
    chk('III-F', 'cycles at the last characterization, F1-F2 / F3', '718,178 / 187,508',
        f"{int(A[A.win == 'F1'].n.max()):,} / {int(A[A.win == 'F3'].n.max()):,}")
    chk('III-F', 'F3 charge-equivalent F1/F2 cycles (Q ratio 0.83/0.27)', '576,000', f'{round(187508 * 0.83 / 0.27, -3):,.0f}')
    Am = A[A.fit == 'joint'].groupby(['p', 'V', 'win']).chg.median().unstack('win')
    for p in PARAMS:
        for V in VOLTAGES:
            r = Am.loc[(p, V)]
            LINES.append(f'| III-F | Table aging row {p} {V} V | | {r.F1:+.1f} / {r.F2:+.1f} / {r.F3:+.1f} | |')
    chk('III-F/VI', 'largest |median change| of Rs, Q1, Q2 (%)', '12', f"{Am.loc[['Rs', 'Q1', 'Q2']].abs().max().max():.0f}")
    chk('III-F/VI', 'largest |median change| of R1, gamma1, gamma2 (%)', '36', f"{Am.loc[['R1', 'gamma1', 'gamma2']].abs().max().max():.0f}")

    # ---------------------------------------------------------------- II-E and IV-A inputs
    section('II-E / IV-A Inputs')
    C9 = R('s09_consistency.csv'); C9 = C9[C9.band == 'our band']
    chk('II-E', 'N2-3 C0 steps: RMS of circuit vs measured voltage (%)', '0.9–4.7', rng(C9.rms_error_pct))
    X = R('s03_inputs_subcycle.csv'); Xr = R('s03_inputs_subcycle_rebuilt.csv')
    chk('IV-A', 'rows of input data', '62', str(len(X)))
    chk('IV-A', 'valid cycles per averaging window', '947–1000', rng(X.n_cycles, 0))
    D = X.merge(Xr, on=['cell', 'carac'], suffixes=('', '_r')); D['d'] = 100 * (D.C / D.C_r - 1)
    for g, txt in zip(['F1', 'F2', 'F3'], ['0.1–1.1', '0.7–2.5', '3.3–6.9']):
        chk('IV-A', f'|raw - rebuilt| capacitance, {g}, from C3 (%)', txt, rng(D[(D.group == g) & (D.carac > 2)].d.abs()))
    chk('IV-A', 'raw - rebuilt before C2, signed (%)', '-5.7–+4.0', rng(D[D.carac == 2].d, 1, True).replace('+-', '-'))
    raw = INPUTS / 'raw_subcycle' / 'raw_subcycle_per_cycle.parquet'
    if raw.exists():
        P = pd.read_parquet(raw); g = P.groupby('cell')
        chk('IV-A', 'cycles logged at 1 s (%)', '45–47', rng(100 * g.dt.apply(lambda x: (x == 1.0).mean()), 0))
        chk('IV-A', 'valid cycles per cell (%)', '99.6–99.96', f"{100 * g.valid.mean().min():.1f}–{100 * g.valid.mean().max():.2f}")
    else:
        LINES.append('| IV-A | cycles logged at 1 s; valid cycles per cell | 45–47; 99.6–99.96 | needs stage 0b (raw_subcycle_per_cycle.parquet) | not run |')

    # ---------------------------------------------------------------- V-A / V-B 40 C results
    section('V-A/V-B Results at 40 C')
    Bt = R('s19_bootstrap.csv'); Pd = R('s19_paired.csv'); PP = R('s19_per_parameter.csv').set_index(['fit', 'p'])
    e = Bt.set_index(['fit', 'V', 'model']).error
    red = [100 * (1 - e[(f, V, 'A1')] / e[(f, V, 'persist')]) for f in ('joint', 'lab') for V in VOLTAGES]
    chk('VI', 'Model A reduction of the no-aging error (%)', '29–50', rng(red, 0))
    jA = [e[('joint', V, 'A1')] for V in VOLTAGES]; jB = [e[('joint', V, 'B1')] for V in VOLTAGES]
    chk('Abstract/V', 'Model A joint-fit error range (%)', '2.2–3.4', rng(jA))
    chk('Abstract/V', 'Model B joint-fit error range (%)', '1.7–3.0', rng(jB))
    chk('V-A', 'Model B joint error at 2.2/3.0/3.8 V (%)', '3.00, 2.20, 1.72', ', '.join(f'{x:.2f}' for x in jB))
    pa = Pd[(Pd.a == 'A1') & (Pd.b == 'persist')]
    chk('V-A', 'Model A - no aging (points)', '0.87–2.99', rng(-pa['diff'], 2))
    chk('V-A', 'cells improved over no aging', '7–8', rng(pa.cells_a_better, 0))
    ps = Pd[(Pd.a == 'A1') & (Pd.b == 'sibling')]
    chk('V-A', 'Model A - sibling, joint (points)', '-0.02–+0.15', rng(ps[ps.fit == 'joint']['diff'], 2, True))
    r = ps[(ps.fit == 'lab') & np.isclose(ps.V, 3.0)].iloc[0]
    chk('V-A', 'Model A - sibling, lab 3.0 V (points, cells)', '+0.78 (0)', f"{r['diff']:+.2f} ({int(r.cells_a_better)})")
    r = Pd[(Pd.a == 'B1') & (Pd.b == 'sibling+first') & (Pd.fit == 'joint') & np.isclose(Pd.V, 2.2)].iloc[0]
    chk('V-A', 'Model B - sibling+first EIS, joint 2.2 V (points)', '+0.70', f"{r['diff']:+.2f}")
    chk('V-A', 'lab 3.8 V: sibling without / with C1 (%)', '2.85 / 3.69', f"{e[('lab', 3.8, 'sibling')]:.2f} / {e[('lab', 3.8, 'sibling+first')]:.2f}")
    chk('V-A', 'lab 3.8 V: Model A / Model B (%)', '2.65 / 3.50', f"{e[('lab', 3.8, 'A1')]:.2f} / {e[('lab', 3.8, 'B1')]:.2f}")
    chk('V-B', 'Rs joint: Model A / Model B (%)', '4.44 / 1.36', f"{PP.loc[('joint', 'Rs'), 'A1']:.2f} / {PP.loc[('joint', 'Rs'), 'B1']:.2f}")
    chk('V-B', 'Q1, Q2 joint, Model A (%)', '1.13–1.36', rng(PP.loc[[('joint', 'Q1'), ('joint', 'Q2')], 'A1'], 2))
    chk('V-B', 'R1, gamma1, gamma2 joint, Model A (%)', '3.0–3.3', rng(PP.loc[[('joint', p) for p in ('R1', 'gamma1', 'gamma2')], 'A1']))
    chk('V-B', 'Model B: Q1, gamma1 (%)', '1.14, 2.74', f"{PP.loc[('joint', 'Q1'), 'B1']:.2f}, {PP.loc[('joint', 'gamma1'), 'B1']:.2f}")
    chk('V-B', 'Model B: Q2, R1, gamma2 (%)', '1.29, 3.32, 4.23', ', '.join(f"{PP.loc[('joint', p), 'B1']:.2f}" for p in ('Q2', 'R1', 'gamma2')))
    ratio = [PP.loc[('joint', p), 'B1'] / TS.loc['joint', p] for p in PARAMS]
    chk('V-B', 'Model B error / trend scatter, joint', '1.2–1.7', rng(ratio))
    chk('V-B', 'Q1: Model B error, scatter (%)', '1.14, 0.88', f"{PP.loc[('joint', 'Q1'), 'B1']:.2f}, {TS.loc['joint', 'Q1']:.2f}")
    chk('V-B', 'Q2: Model B error, scatter (%)', '1.29, 0.75', f"{PP.loc[('joint', 'Q2'), 'B1']:.2f}, {TS.loc['joint', 'Q2']:.2f}")

    # ---------------------------------------------------------------- V-C pooled vs separate
    section('V-C Pooling')
    pv = Pd[Pd.b.isin(['S', 'S+first'])]
    chk('V-C', 'lab fit: largest |pooled - separate| (points)', '0.06', f"{pv[pv.fit == 'lab']['diff'].abs().max():.2f}")
    pj = pv[pv.fit == 'joint'].set_index(['V', 'a'])
    chk('V-C', 'joint 2.2 V: pooled - separate, Model A / B (points)', '-0.17 / -0.23', f"{pj.loc[(2.2, 'A1'), 'diff']:.2f} / {pj.loc[(2.2, 'B1'), 'diff']:.2f}")
    chk('V-C', 'joint 3.0 V: pooled - separate, Model B (points)', '-0.14', f"{pj.loc[(3.0, 'B1'), 'diff']:.2f}")
    chk('V-C', 'cells better in those three cases', '6, 6, 6', ', '.join(str(int(pj.loc[k, 'cells_a_better'])) for k in [(2.2, 'A1'), (2.2, 'B1'), (3.0, 'B1')]))
    rest = pj.drop([(2.2, 'A1'), (2.2, 'B1'), (3.0, 'B1')])
    chk('V-C', 'other joint differences at most (points)', '0.1', f"{rest['diff'].abs().max():.1f}")
    chk('VI', 'largest pooled - separate difference at 40 C (points)', '0.23', f"{pv['diff'].abs().max():.2f}")

    # ---------------------------------------------------------------- V-D 25 C
    section('V-D 25 C')
    Su = R('s16_n23_subcycle.csv'); S16 = R('s16_n23_predictions.csv'); S20 = R('s20_n23_pooled_predictions.csv')
    chk('V-D', 'N2-3 sub-cycle capacitance F1/F2/F3 (F)', '3367, 3315, 3330', ', '.join(f'{x:.0f}' for x in Su.C_sub))
    chk('V-D', 'training maxima F1/F2/F3 (F)', '2643, 3186, 2627', ', '.join(f'{S16[S16.window == g].C_train_max.iloc[0]:.0f}' for g in ('F1', 'F2', 'F3')))

    def avg(Rr):
        a = Rr.groupby(['V', 'fit', 'p']).agg(meas=('measured_25C', 'first'), pred=('predicted', 'mean'),
                                              fresh=('fresh_40C_median', 'first')).reset_index()
        a['e'] = 100 * (a.pred / a.meas - 1); a['ef'] = 100 * (a.fresh / a.meas - 1); return a
    a20, a16 = avg(S20), avg(S16)
    spread = S20.groupby(['V', 'fit', 'p']).predicted.agg(lambda x: 100 * (x.max() - x.min()) / x.mean())
    chk('V-D', 'window codes: median / largest spread of predictions (%)', '1.9 / 11', f'{spread.median():.1f} / {spread.max():.0f}')
    LINES.append(f'| V-D | (largest spread is for) | gamma2 | {spread.idxmax()[2]} | |')
    chk('V-D', 'fresh-40 C reference, overall error (%)', '13.7', f'{a20.ef.abs().mean():.1f}')
    chk('V-D', 'Model A single model, overall error (%)', '13.1', f'{a20.e.abs().mean():.1f}')
    chk('V-D', 'separate models, overall error (%)', '12.6', f'{a16.e.abs().mean():.1f}')
    byV = a20.groupby('V').apply(lambda q: q.e.abs().mean() < q.ef.abs().mean(), include_groups=False)
    chk('V-D', 'Model A better than the reference at', '2.2, 3.0 V', ', '.join(f'{v:.1f}' for v, b in byV.items() if b) + ' V')
    q = lambda a, p: a[a.p == p]
    chk('V-D', 'Rs underestimated by (%)', '3–11', rng(-q(a20, 'Rs').e, 0))
    chk('V-D', 'Q2 |error| at most (%)', '12', f"{q(a20, 'Q2').e.abs().max():.0f}")
    q1 = q(a20, 'Q1'); big = q1[q1.e.abs() > 10]
    chk('V-D', 'Q1 |error| at most, except one case (%)', '4', f"{q1[q1.e.abs() <= 10].e.abs().max():.0f}")
    chk('V-D', 'the exception: lab Q1 at 2.2 V (%)', '+22', ', '.join(f'{r.fit} {r.V} V {r.e:+.0f}' for r in big.itertuples()).split(' V ')[-1])
    und = lambda a: (a.p == 'R1') & (a.fit == 'joint') & np.isclose(a.V, 2.2)
    r1 = a20[(a20.p == 'R1') & ~und(a20)]
    chk('V-D', 'R1 underestimated by (%)', '20–24', rng(-r1.e, 0))
    chk('V-D', 'gamma1 underestimated by (%)', '9–30', rng(-q(a20, 'gamma1').e, 0))
    q38 = lambda a: a[(a.p == 'Q2') & np.isclose(a.V, 3.8)].e
    chk('V-D', 'Q2 at 3.8 V shortfall: single / separate (%)', '11–12 / 5–6', f'{rng(-q38(a20), 0)} / {rng(-q38(a16), 0)}')
    fac = S20[S20.p == 'R1'].groupby('V').factor_N13.first()
    chk('V-D', 'N1-3 temperature factors 2.2/3.0/3.8 V', '1.23, 1.20, 1.15', ', '.join(f'{x:.2f}' for x in fac))
    r1['ec'] = 100 * (r1.pred * r1.V.map(fac) / r1.meas - 1)
    chk('V-D', 'corrected R1 |error| (%)', '2–13', rng(r1.ec.abs(), 0))
    chk('V-D', 'corrected R1 signed, 2.2 V (%)', '-1.7', f"{r1[np.isclose(r1.V, 2.2)].ec.iloc[0]:.1f}")
    chk('V-D', 'corrected R1 signed, 3.0 V (%)', '-6.7–-4.6', rng(r1[np.isclose(r1.V, 3.0)].ec))
    chk('V-D', 'corrected R1 signed, 3.8 V (%)', '-13.2–-10.4', rng(r1[np.isclose(r1.V, 3.8)].ec))
    rs = q(a20, 'Rs').copy(); rs['ec'] = 100 * (rs.pred * rs.V.map(fac) / rs.meas - 1)
    chk('V-D', 'same factor on Rs would overshoot by (%)', '6–19', rng(rs.ec, 0))

    # ---------------------------------------------------------------- V-E forecasting
    section('V-E Forecasting')
    Fc = R('s22_forecast_summary.csv')
    chk('V-E', 'hold error one ahead (%)', '1.5–2.9', rng(Fc[Fc.horizon == 1].hold))
    chk('V-E', 'hold error three ahead (%)', '2.7–4.4', rng(Fc[Fc.horizon == 3].hold))
    chk('V-E', 'Model A change relative to hold (%)', '-2.6–+3.9', rng(100 * Fc.skill, 1, True))
    nl = Fc[~((Fc.fit == 'lab') & np.isclose(Fc.V, 3.8))]
    chk('V-E', 'cells better, all but lab 3.8 V (at most)', '6', str(int(nl.cells_better.max())))
    chk('V-E', 'cells better, lab 3.8 V', '7–8', rng(Fc[(Fc.fit == 'lab') & np.isclose(Fc.V, 3.8)].cells_better, 0))

    # ---------------------------------------------------------------- VI logging (Cramer-Rao)
    section('VI Logging')
    Cr = R('s07_crb.csv').groupby('dt_s')[['R1', 'Q1', 'gamma1']].median()
    chk('VI', 'CRB at 0.5 s, smallest of R1, Q1, gamma1 medians (> 800 %)', '>800', '>800' if Cr.loc[0.5].min() > 800 else f'{Cr.loc[0.5].min():.0f}')
    chk('VI', 'CRB at 10 ms, largest median (%)', '7.5', f'{Cr.loc[0.01].max():.1f}')

    # ---------------------------------------------------------------- tables for main.tex
    tex = ['% rows of the paper tables, regenerated by s24_paper_numbers.py', '% Table comparison']
    for fit, lab in (('joint', 'Joint'), ('lab', 'Lab')):
        for V in VOLTAGES:
            b = Bt[(Bt.fit == fit) & np.isclose(Bt.V, V)].set_index('model')
            cell = lambda m: f'{b.error[m]:.2f} [{b.lo[m]:.2f}, {b.hi[m]:.2f}]'
            tex.append(f'{lab} & {V} & ' + ' & '.join(cell(m) for m in ('persist', 'sibling', 'A1', 'sibling+first', 'B1')) + ' \\\\')
    tex.append('% Table paired')
    sg = lambda x: f'{x:+.2f}'.replace('-', '$-$')
    for fit, lab in (('joint', 'Joint'), ('lab', 'Lab')):
        for V in VOLTAGES:
            p = Pd[(Pd.fit == fit) & np.isclose(Pd.V, V)].set_index(['a', 'b'])
            mk = lambda k: f'\\makecell{{{sg(p.loc[k, "diff"])} ({int(p.loc[k, "cells_a_better"])})\\\\{{}}[{sg(p.loc[k, "lo"])}, {sg(p.loc[k, "hi"])}]}}'
            tex.append(f'{lab} & {V} & ' + ' & '.join(mk(k) for k in [('A1', 'persist'), ('A1', 'sibling'), ('B1', 'sibling+first')]) + ' \\\\[2pt]')
    tex.append('% Table forecast')
    for fit, lab in (('joint', 'Joint'), ('lab', 'Lab')):
        for V in VOLTAGES:
            f = Fc[(Fc.fit == fit) & np.isclose(Fc.V, V)].set_index('horizon')
            tex.append(f'{lab} & {V} & ' + ' & '.join(f'{f.hold[h]:.2f} & {f'{100 * f.skill[h]:+.1f}'.replace('-', '$-$')} ({int(f.cells_better[h])})' for h in (1, 2, 3)) + ' \\\\')
    tex.append('% Table aging (joint fit, median % change C1 -> last, F1 & F2 & F3)')
    nm = {'gamma1': '$\\gamma_1$', 'gamma2': '$\\gamma_2$'}
    for p in PARAMS:
        for i, V in enumerate(VOLTAGES):
            r = Am.loc[(p, V)]
            tex.append(f"{(nm.get(p, '$' + p[0] + '_' + p[1:] + '$') if i == 0 else '')} & {V} & " + ' & '.join(f'{x:+.1f}'.replace('-', '$-$') for x in (r.F1, r.F2, r.F3)) + ' \\\\')
    (RESULTS / 'paper_tables.tex').write_text('\n'.join(tex) + '\n')

    head = ['# Every number in the paper, recomputed', '',
            f'{N_OK[0]} of {N_OK[1]} checks agree with the text as written. Lines marked CHECK differ only in rounding '
            'or wording if the value is still right; look at each one.', '',
            '| Section | Quantity | Paper | Recomputed | |', '|---|---|---|---|---|']
    (RESULTS / 'paper_numbers.md').write_text('\n'.join(head + LINES) + '\n')
    print('\n'.join(l for l in LINES if 'CHECK' in l or 'not run' in l))
    print(f'{N_OK[0]} of {N_OK[1]} numbers agree; full list in results/paper_numbers.md, table rows in results/paper_tables.tex')
