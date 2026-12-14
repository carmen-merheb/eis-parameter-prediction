"""Step 14 - Figs. 1-5 of the paper, from the result files of steps 1-9 (300 dpi PNG in figures/).

Fig. 1  B1 at 2.2 V, C1 and C10: measured spectrum with the lab and joint fits   (s02)
Fig. 2  error per parameter, mean over the three voltages, against the scatter of the fitted values (s04, s05)
Fig. 3  measured and predicted Rs and Q2 at 2.2 V for B1, B4, B7 (joint fit)      (s02, s05)
Fig. 4  median error of the recovered parameters and Cramer-Rao bound against the logging interval (s07)
Fig. 5  (a) N2-3: C0 test vs its own EIS; (b) N1-3 at 100 mHz, without and with the correction (s09)
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter
from figstyle import *
from config import PARAMS, RESULTS, FIGURES, N23
from eis import load, impedance, common_band
from td import step

LAB = dict(zip(PARAMS, ['Rs', 'R1', 'Q1', 'γ1', 'Q2', 'γ2']))
T = pd.read_csv(RESULTS / 's02_eis_parameters.csv')


def fig1():
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.5), gridspec_kw={'width_ratios': [1.25, 1]})
    for ax, (xl, yl) in zip(axs, (((0.68, 1.38), None), ((0.70, 1.0), (0, 0.45)))):
        for k, col, lab in ((1, BLUE, 'B1, C1 (0 cycles)'), (10, ORANGE, 'B1, C10 (718k cycles)')):
            omega, Z, _ = load(1, k, 2.2, common_band()[2.2])
            ax.plot(Z.real * 1e3, -Z.imag * 1e3, 'o', ms=3.2, mfc='white', mec=col, mew=1, label=f'{lab}, measured')
            r = T[(T.cell == 1) & (T.carac == k) & np.isclose(T.V, 2.2)].iloc[0]
            w = np.logspace(np.log10(omega.min()), np.log10(omega.max()), 400)
            for fit, ls in (('lab', '-'), ('joint', '--')):
                z = impedance(w, [r[f'{p}_{fit}'] for p in PARAMS]); ax.plot(z.real * 1e3, -z.imag * 1e3, ls, color=col, lw=1.2)
        ax.set_xlim(*xl)
        if yl:
            ax.set_ylim(*yl)
        else:
            ax.set_ylim(bottom=0)
        ax.set_xlabel('Re(Z) (mΩ)'); ax.set_ylabel('−Im(Z) (mΩ)')
    axs[0].set_title('(a) capacitive part, down to 10 mHz', loc='left'); axs[1].set_title('(b) high-frequency arc (R1, Q1, γ1)', loc='left')
    axs[0].plot([], [], '-', color=INK2, lw=1.2, label='lab fit'); axs[0].plot([], [], '--', color=INK2, lw=1.2, label='joint fit')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', ncol=4, bbox_to_anchor=(0.5, 1.09), handlelength=2.2)
    fig.tight_layout(); fig.savefig(FIGURES / 'fig1_nyquist.png'); plt.close(fig)


def fig2():
    S = pd.read_csv(RESULTS / 's05_summary.csv'); G = pd.read_csv(RESULTS / 's04_trajectory_scatter.csv')
    N = pd.read_csv(RESULTS / 's04_noise_floor.csv'); N = N[(N.stat == 'mean_abs_dev') & (N.level == 'KK')].set_index('fit')
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for ax, fit in zip(axs, ('lab', 'joint')):
        q = S[S.fit == fit].groupby('p')[['persist', 'sibling+first', 'N+first', 'S+first']].mean().loc[PARAMS]
        sc = G[G.fit == fit].groupby('parameter').scatter_pct.median().loc[PARAMS]
        x = np.arange(6); w = 0.2
        ax.bar(x - 1.5 * w, q['persist'], w, color='#c8c8c8', label='no ageing (first EIS)')
        ax.bar(x - 0.5 * w, q['sibling+first'], w, color='#8a8a8a', label='sibling mean + first EIS')
        ax.bar(x + 0.5 * w, q['N+first'], w, color=BLUE, label='GP: cycle count + first EIS')
        ax.bar(x + 1.5 * w, q['S+first'], w, color=ORANGE, label='GP: sub-cycle + first EIS')
        ax.plot(x, sc.values, '_', color=INK, ms=18, mew=2.2, label='scatter of fitted values around each cell\'s trend')
        ax.plot(x, N.loc[fit, PARAMS].values, 'o', mfc='white', mec=INK, ms=4, mew=1, label='white-noise refit spread (KK noise level)')
        ax.set_xticks(x); ax.set_xticklabels([LAB[p] for p in PARAMS]); ax.grid(axis='x', visible=False)
        ax.set_title(f'({"a" if fit == "lab" else "b"}) {fit} fit', loc='left'); ax.set_yscale('log')
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    axs[0].set_ylabel('Mean absolute error (% of mean)')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.13))
    fig.tight_layout(); fig.savefig(FIGURES / 'fig2_errors.png'); plt.close(fig)


def fig3():
    B = pd.read_csv(RESULTS / 's05_predictions.csv'); B = B[np.isclose(B.V, 2.2) & (B.fit == 'joint')]
    t2 = T[np.isclose(T.V, 2.2) & T.use]
    fig, axs = plt.subplots(2, 3, figsize=(7.0, 3.6), sharex='col')
    for j, (c, g) in enumerate(((1, 'F1'), (4, 'F2'), (7, 'F3'))):
        for i, (p, s, unit) in enumerate((('Rs', 1e3, 'Rs (mΩ)'), ('Q2', 1, 'Q2 (F·s^-γ)'))):
            ax = axs[i, j]; q = B[(B.cell == c) & (B.p == p)].sort_values('cycles'); t = t2[t2.cell == c].sort_values('cycles')
            ax.plot(t.cycles / 1e3, t[f'{p}_joint'] * s, 'o', ms=3.5, mfc='white', mec=INK, mew=1, label='measured (joint fit)')
            ax.plot(q.cycles / 1e3, q['sibling+first'] * s, '-', color='#9a9a9a', lw=1.2, label='sibling mean + first EIS')
            ax.plot(q.cycles / 1e3, q['N+first'] * s, '-', color=BLUE, lw=1.4, marker='s', ms=2.5, label='GP: cycle count + first EIS')
            ax.plot(q.cycles / 1e3, q['S+first'] * s, '--', color=ORANGE, lw=1.4, marker='^', ms=2.5, label='GP: sub-cycle + first EIS')
            if j == 0:
                ax.set_ylabel(unit)
            if i == 0:
                ax.set_title(f'B{c} ({g})', loc='left')
            if i == 1:
                ax.set_xlabel('Cycles (thousands)')
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc='upper center', ncol=4, bbox_to_anchor=(0.5, 1.05))
    fig.tight_layout(); fig.savefig(FIGURES / 'fig3_trajectories.png'); plt.close(fig)


def fig4():
    d = pd.read_csv(RESULTS / 's07_logging_rate.csv'); c = pd.read_csv(RESULTS / 's07_crb.csv')
    m = d.groupby(['cell', 'dt_s'])[PARAMS].median().reset_index().groupby('dt_s')[PARAMS].median()
    b = c.groupby('dt_s')[PARAMS].median()
    fig, ax = plt.subplots(figsize=(W1, 2.8))
    cols = dict(zip(PARAMS, [BLUE, ORANGE, AQUA, YELLOW, VIOLET, MAGENTA])); nudge = {'R1': 0.8, 'gamma1': 1.25, 'gamma2': 1.35, 'Rs': 0.75}
    x = m.index.values * 1e3
    ax.axvspan(400, 800, color='#efefef', zorder=0, lw=0)
    for p in PARAMS:
        ax.plot(x, m[p], '-o', color=cols[p], ms=3.5, lw=1.4, zorder=3)
        ax.plot(b.index.values * 1e3, b[p], ':', color=cols[p], lw=1.1, zorder=2)
        ax.text(x[-1] * 1.13, m[p].iloc[-1] * nudge.get(p, 1), LAB[p], color=INK, fontsize=7.5, va='center')
    ax.plot([], [], '-o', color=INK2, ms=3, label='recovered (median)'); ax.plot([], [], ':', color=INK2, label='Cramér-Rao bound')
    ax.legend(loc='upper left', fontsize=6.8)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(8, 800)
    ax.xaxis.set_major_locator(FixedLocator([10, 20, 50, 100, 200, 500])); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}')); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.text(560, ax.get_ylim()[0] * 2.5, 'our\nlogging', ha='center', fontsize=6.8, color=INK2)
    ax.set_xlabel('Logging interval (ms)'); ax.set_ylabel('Relative error (%)')
    fig.savefig(FIGURES / 'fig4_logging.png'); plt.close(fig)


def fig5():
    d = pd.read_excel(N23 / '20160912_C0_N2-3.xlsx'); st = {k: g.reset_index(drop=True) for k, g in d.groupby('Step_Index')}
    F = pd.read_csv(RESULTS / 's09_n23_fits.csv'); F = F[(F.band == 'our band') & (F.fit == 'lab')]
    X = pd.read_csv(RESULTS / 's09_transfer_N13.csv')
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4))
    ax = axs[0]
    for V, k, kp, col, lab in ((2.2, 7, 6, BLUE, '2.2 V, +10 A'), (3.8, 9, 8, ORANGE, '3.8 V, −10 A')):
        g, gp = st[k], st[kp]; dI = g.Current.median() - gp.Current.iloc[-1]; t = g.Step_Time.values; m = t <= 30
        dv = (g.Voltage.values[m] - gp.Voltage.iloc[-1]) * 1e3 * np.sign(dI)
        p = F[np.isclose(F.V, V)][PARAMS].iloc[0].values; tt = np.linspace(0.05, 30, 300)
        ax.plot(tt, abs(dI) * step(tt, p) * 1e3, '-', color=col, lw=1.4, label=f'{lab}, from EIS')
        ax.plot(t[m][::2], dv[::2], 'o', ms=3, mfc='white', mec=col, mew=0.9, label=f'{lab}, measured')
    ax.set_xlabel('Time after the current step (s)'); ax.set_ylabel('|Voltage change| (mV)'); ax.set_xlim(0, 30); ax.set_ylim(0, 115)
    ax.legend(loc='upper left'); ax.set_title('(a) N2-3: C0 test vs its own EIS (25 °C)', loc='left')
    ax = axs[1]
    X = pd.concat([X[X.quantity == 'C'], X[X.quantity == 'R']])
    before, after = X.error_uncorrected_pct.values, X.error_corrected_pct.values
    labels = [f'{q}, {V:.1f} V' for q, V in zip(X.quantity, X.V)]
    x = np.arange(len(X)); wdt = 0.36
    ax.bar(x - wdt / 2 - 0.01, before, wdt, color='#b8b8b8', label='40 °C model, no correction')
    ax.bar(x + wdt / 2 + 0.01, after, wdt, color=BLUE, label='corrected with N2-3')
    for xi, v in zip(x, after):
        ax.text(xi + wdt / 2 + 0.01, v + 0.4, f'{v:.1f}', ha='center', fontsize=6.8, color=INK)
    for xi, v in zip(x, before):
        ax.text(xi - wdt / 2 - 0.01, v + 0.4, f'{v:.1f}', ha='center', fontsize=6.8, color=INK2)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=6.8); ax.set_ylabel('|Error| on N1-3 (%)'); ax.set_ylim(0, 27)
    ax.grid(axis='x', visible=False); ax.legend(loc='upper left'); ax.set_title('(b) 100 mHz values of a second cell, N1-3', loc='left')
    fig.tight_layout(); fig.savefig(FIGURES / 'fig5_25C.png'); plt.close(fig)


if __name__ == '__main__':
    for f in (fig1, fig2, fig3, fig4, fig5):
        f(); print(f.__name__, 'ok')
