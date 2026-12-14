"""Step 21 - Figs. 1-5 of the paper (redraws step 14's Fig. 1 in the same style as Figs. 2-5).

Fig. 1  measured and fitted impedance of B1 at 2.2 V, C1 and C10

Fig. 2  sub-cycle inputs against cycle count, one panel per voltage window, with N2-3 at 25 C
Fig. 3  measured and predicted R1 and Q2 at 3.0 V (joint fit) for B1, B4, B7
Fig. 4  Model B predicted against measured, six parameters, joint fit
Fig. 5  Model A error for N2-3 at 25 C, with the N1-3 temperature factor on R1

In : results/s02_eis_parameters.csv, s03_inputs_subcycle.csv, s16_n23_subcycle.csv, s05_predictions.csv,
     s19_pooled_predictions.csv, s19_per_parameter.csv, s20_n23_pooled_predictions.csv
Out: figures/fig1_nyquist.png, fig2_subcycle_inputs.png, fig3_trajectories.png, fig4_parity.png, fig5_25C.png
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]; R = ROOT / 'results'; OUT = ROOT / 'figures'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.direction': 'out', 'ytick.direction': 'out', 'legend.frameon': False,
                     'axes.titlelocation': 'left', 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'pdf.fonttype': 42})


def letter(ax, s):
    ax.text(-0.18, 1.02, s, transform=ax.transAxes, fontweight='bold', fontsize=10, va='bottom')


T = pd.read_csv(R / 's02_eis_parameters.csv'); I = pd.read_csv(R / 's03_inputs_subcycle.csv'); S = pd.read_csv(R / 's16_n23_subcycle.csv')
P19 = pd.read_csv(R / 's19_pooled_predictions.csv'); P5 = pd.read_csv(R / 's05_predictions.csv')
PP = pd.read_csv(R / 's19_per_parameter.csv').set_index(['fit', 'p']); s20 = pd.read_csv(R / 's20_n23_pooled_predictions.csv')
COL = {'F1': '#0072B2', 'F2': '#D55E00', 'F3': '#009E73'}
VC = {2.2: ('#0072B2', 'o'), 3.0: ('#D55E00', 's'), 3.8: ('#009E73', '^')}

# ---- Fig. 1
import sys; sys.path.insert(0, str(ROOT / 'lib'))
from eis import load, impedance, common_band
from config import PARAMS
C1C = {1: '#0072B2', 10: '#D55E00'}; L1 = {1: 'B1, C1 (0 cycles)', 10: 'B1, C10 (718k cycles)'}
fig, axs = plt.subplots(1, 2, figsize=(7.16, 2.6), gridspec_kw={'width_ratios': [1.25, 1]})
for i, (ax, (xl, yl)) in enumerate(zip(axs, (((0.68, 1.38), None), ((0.70, 1.0), (0, 0.45))))):
    for k in (1, 10):
        om, Z, _ = load(1, k, 2.2, common_band()[2.2])
        ax.plot(Z.real * 1e3, -Z.imag * 1e3, 'o', ms=3.2, mfc='white', mec=C1C[k], mew=1, label=f'{L1[k]}, measured' if i == 0 else None)
        r = T[(T.cell == 1) & (T.carac == k) & np.isclose(T.V, 2.2)].iloc[0]
        w = np.logspace(np.log10(om.min()), np.log10(om.max()), 400)
        for fit, ls in (('lab', '-'), ('joint', '--')):
            z = impedance(w, [r[f'{p}_{fit}'] for p in PARAMS]); ax.plot(z.real * 1e3, -z.imag * 1e3, ls, color=C1C[k], lw=1.2)
    ax.set_xlim(*xl); ax.set_ylim(*(yl if yl else (0, None))); ax.set_xlabel('Re($Z$) (m$\\Omega$)'); letter(ax, 'ab'[i])
axs[0].set_ylabel('$-$Im($Z$) (m$\\Omega$)')
axs[0].set_title('Common band, down to 10 mHz'); axs[1].set_title('High-frequency arc ($R_1$, $Q_1$, $\\gamma_1$)')
axs[0].plot([], [], '-', color='#444444', lw=1.2, label='Laboratory fit'); axs[0].plot([], [], '--', color='#444444', lw=1.2, label='Joint fit')
fig.legend(*axs[0].get_legend_handles_labels(), loc='upper center', ncol=4, bbox_to_anchor=(0.5, 1.07), handlelength=2.2)
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=1.5); fig.savefig(OUT / 'fig1_nyquist.png'); plt.close(fig)

# ---- Fig. 2
cyc = T[np.isclose(T.V, 3.0)][['cell', 'carac', 'cycles', 'cycles_xlsx']].drop_duplicates(['cell', 'carac'])
cyc['n'] = np.where(cyc.cell >= 7, cyc.cycles_xlsx, cyc.cycles)
D = I.merge(cyc[['cell', 'carac', 'n']], on=['cell', 'carac'])
RANGE = {'F1': 'F1: 2.2–3.0 V', 'F2': 'F2: 3.0–3.8 V', 'F3': 'F3: 2.2–3.8 V'}
MK, DS = ['o', 's', '^'], ['-', '--', ':']
TXT = {'F1': (0.30, 0.96), 'F3': (0.45, 0.96)}
fig, axs = plt.subplots(1, 3, figsize=(7.16, 2.4))
for i, (ax, g) in enumerate(zip(axs, ['F1', 'F2', 'F3'])):
    xs, ys, labs = [], [], []
    for k, c in enumerate(sorted(D[D.group == g].cell.unique())):
        q = D[D.cell == c].sort_values('n')
        ax.plot(q.n / 1e3, q.C, marker=MK[k], ms=3.5, lw=0.9, ls=DS[k], color=COL[g], mfc='white' if k == 1 else COL[g])
        xs.append(q.n.values / 1e3); ys.append(q.C.values); labs.append(f'B{c}')
    s = S[S.window == g].C_sub.iloc[0]
    if g == 'F2':
        ax.plot(0, s, marker='*', ms=9, color=COL[g], mec='black', mew=0.5, ls='none', zorder=5)
        ax.annotate('N2-3, 25 °C', xy=(0, s), xytext=(120, s), fontsize=8, va='center', arrowprops=dict(arrowstyle='-', lw=0.6, color='#6B6B6B'))
    else:
        ax.text(*TXT[g], f'N2-3 at 25 °C: {s:.0f} F\n(above the axis)', transform=ax.transAxes, fontsize=8, va='top', color='#6B6B6B')
    ax.set_title(RANGE[g]); ax.set_xlabel('Cycle count (thousands)'); ax.margins(0.05)
    xm = max(x.max() for x in xs); ax.set_xlim(-0.05 * xm, xm * 1.32)
    if g == 'F3':
        ax.set_ylim(top=ax.get_ylim()[1] + 25)
    ends = np.array([y[-1] for y in ys]); order = np.argsort(ends); lo, hi = ax.get_ylim(); pos = ends.copy()
    for a, b in zip(order[:-1], order[1:]):
        if pos[b] - pos[a] < (hi - lo) * 0.095:
            pos[b] = pos[a] + (hi - lo) * 0.095
    for x, l, p in zip(xs, labs, pos):
        ax.text(x[-1] + xm * 0.04, p, l, fontsize=8, va='center', color=COL[g])
    letter(ax, 'abc'[i])
axs[0].set_ylabel('Sub-cycle capacitance (F)'); axs[1].set_ylim(top=S[S.window == 'F2'].C_sub.iloc[0] + 60)
fig.tight_layout(w_pad=1.2); fig.savefig(OUT / 'fig2_subcycle_inputs.png'); plt.close(fig)

# ---- Fig. 3
Q = P19.merge(P5[['V', 'fit', 'p', 'cell', 'carac', 'cycles']], on=['V', 'fit', 'p', 'cell', 'carac'])
params = [('R1', '$R_1$ (m$\\Omega$)', 1e3), ('Q2', '$Q_2$ (F s$^{-\\gamma_2}$)', 1)]
SER = [('A1', 'Model A', '#0072B2', '-', 'o'), ('B1', 'Model B', '#D55E00', '--', 's'), ('sibling', 'Sibling cells', '#7F7F7F', ':', '^')]
fig, axs = plt.subplots(2, 3, figsize=(7.16, 4.0), sharex='col')
for j, c in enumerate([1, 4, 7]):
    for i, (p, lab, sc) in enumerate(params):
        ax = axs[i, j]
        q = Q[(Q.cell == c) & np.isclose(Q.V, 3.0) & (Q.fit == 'joint') & (Q.p == p)].sort_values('cycles')
        m1 = T[(T.cell == c) & np.isclose(T.V, 3.0) & (T.carac == 1)]
        for k, nm, col, ls, mk in SER:
            ax.plot(q.cycles / 1e3, q[k] * sc, color=col, ls=ls, lw=1.1, marker=mk, ms=3, mfc='white', label=nm)
        ax.plot(np.r_[0, q.cycles / 1e3], np.r_[m1[f'{p}_joint'].iloc[0], q.true] * sc, 'o', color='black', ms=4, zorder=5, label='Measured')
        ax.margins(0.06)
        if i == 0:
            ax.set_title(f'B{c} ({ {1: "F1", 4: "F2", 7: "F3"}[c] })')
        if i == 1:
            ax.set_xlabel('Cycle count (thousands)')
        if j == 0:
            ax.set_ylabel(lab)
        letter(ax, 'abcdef'[i * 3 + j])
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=4, bbox_to_anchor=(0.5, 1.04))
fig.tight_layout(rect=(0, 0, 1, 0.95), w_pad=1.0, h_pad=0.6); fig.savefig(OUT / 'fig3_trajectories.png'); plt.close(fig)

# ---- Fig. 4
PAR = [('Rs', '$R_s$ (m$\\Omega$)', 1e3), ('R1', '$R_1$ (m$\\Omega$)', 1e3), ('Q1', '$Q_1$ (F s$^{-\\gamma_1}$)', 1),
       ('gamma1', '$\\gamma_1$', 1), ('Q2', '$Q_2$ (F s$^{-\\gamma_2}$)', 1), ('gamma2', '$\\gamma_2$', 1)]
fig, axs = plt.subplots(2, 3, figsize=(7.16, 4.6))
for i, (ax, (p, lab, sc)) in enumerate(zip(axs.flat, PAR)):
    q = P19[(P19.fit == 'joint') & (P19.p == p)]
    for V, (col, mk) in VC.items():
        r = q[np.isclose(q.V, V)]
        ax.plot(r.true * sc, r.B1 * sc, mk, color=col, ms=3.2, alpha=0.85, mec='none', label=f'{V:.1f} V')
    lo = min(q.true.min(), q.B1.min()) * sc; hi = max(q.true.max(), q.B1.max()) * sc; pad = (hi - lo) * 0.05
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color='#6B6B6B', lw=0.7, zorder=0)
    ax.set_xlim(lo - pad, hi + pad); ax.set_ylim(lo - pad, hi + pad); ax.set_aspect('equal', adjustable='box')
    ax.set_title(lab); ax.text(0.04, 0.95, f'error {PP.loc[("joint", p), "B1"]:.1f} %', transform=ax.transAxes, va='top', fontsize=8)
    if i >= 3:
        ax.set_xlabel('Measured')
    if i % 3 == 0:
        ax.set_ylabel('Predicted (Model B)')
    letter(ax, 'abcdef'[i])
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.03), markerscale=1.5)
fig.tight_layout(rect=(0, 0, 1, 0.95), w_pad=0.8, h_pad=0.8); fig.savefig(OUT / 'fig4_parity.png'); plt.close(fig)

# ---- Fig. 5
G = s20.groupby(['V', 'fit', 'p']).agg(err=('error_pct', 'mean'), cerr=('error_corrected_pct', 'mean'), und=('R1_undetermined', 'first')).reset_index()
ROWS = [('Rs', '$R_s$'), ('R1', '$R_1$'), ('R1c', '$R_1$ × N1-3 factor'), ('Q1', '$Q_1$'), ('gamma1', '$\\gamma_1$'), ('Q2', '$Q_2$'), ('gamma2', '$\\gamma_2$')]
OFF = {2.2: -0.22, 3.0: 0.0, 3.8: 0.22}
fig, axs = plt.subplots(1, 2, figsize=(7.16, 2.9), sharey=True)
for i, (ax, fit) in enumerate(zip(axs, ['joint', 'lab'])):
    ax.axvline(0, color='#6B6B6B', lw=0.7, zorder=0)
    for y, (p, lab) in enumerate(ROWS):
        for V, (col, mk) in VC.items():
            r = G[(G.fit == fit) & np.isclose(G.V, V) & (G.p == ('R1' if p == 'R1c' else p))].iloc[0]
            if p.startswith('R1') and r.und:
                ax.text(2, y + OFF[V], 'n.d.', fontsize=7, va='center', color=col); continue
            ax.plot(r.cerr if p == 'R1c' else r.err, y + OFF[V], mk, color=col, ms=4.5, mfc=col if p != 'R1c' else 'white',
                    label=f'{V:.1f} V' if y == 0 else None)
    ax.set_xlabel('Error at 25 °C (%)'); ax.set_title('Joint fit' if fit == 'joint' else 'Laboratory fit'); ax.set_xlim(-38, 28)
    letter(ax, 'ab'[i])
axs[0].set_yticks(range(len(ROWS))); axs[0].set_yticklabels([l for _, l in ROWS]); axs[0].set_ylim(len(ROWS) - 0.5, -0.5)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc='upper center', ncol=3, bbox_to_anchor=(0.55, 1.04))
fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=1.2); fig.savefig(OUT / 'fig5_25C.png'); plt.close(fig)
print('figures written to', OUT)
