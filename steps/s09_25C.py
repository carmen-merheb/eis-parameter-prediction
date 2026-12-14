"""Step 9 - the 25 C data of N2-3 and N1-3 (Section 5-E, Fig. 5).

1. N2-3's EIS (V1-V5 = 2.2, 2.6, 3.0, 3.4, 3.8 V) fitted like B1-B8: over its whole capacitive part ('full band'),
   and over the common band of B1-B8 at the same voltage ('our band', step 1).
2. EIS vs C0 test: the voltage change after each current step from rest in N2-3's C0 charge/discharge test, measured
   and computed from its own EIS (exact step response, lib/td.py). RMS error as % of the RMS measured change.
3. N2-3 at 25 C against the eight cells' first EIS at 40 C (lab fit, our band): Rs + R1 and Q2.
4. Transfer to a second cell: C and R at 100 mHz (nearest measured frequency, as in the lab's Comparison_allPlots.m:
   C = -1/(omega Im Z), R = Re Z). Prediction for N1-3 without correction = median of B1-B8's first EIS at 40 C;
   with correction = that median x the per-voltage factor N2-3 / median, learned on N2-3 alone.

In : inputs/N2-3 (V1-V5.txt, 20160912_C0_N2-3.xlsx, Capa_f_lot3.xlsx), results/s01_eis_fits.csv, results/s02_eis_parameters.csv
Out: results/s09_n23_fits.csv, s09_consistency.csv, s09_n23_vs_40C.csv, s09_transfer_N13.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd, openpyxl
from config import N23, PARAMS, RESULTS
from eis import read_spectrum, capacitive, lab_fit, joint_fit, rel_residual, spectrum_path, common_band
from td import step

N23_V = {1: 2.2, 2: 2.6, 3: 3.0, 4: 3.4, 5: 3.8}
# (EIS voltage, step index in the C0 file, index of the rest step before it, window in s)
CASES = [(2.2, 7, 6, 30), (2.2, 11, 10, 5), (3.0, 2, 1, 30), (3.8, 9, 8, 30), (3.8, 14, 13, 5)]


def fit_n23(S01):
    fs = pd.Series(common_band())
    rows = []
    for k, V in N23_V.items():
        omega, Z = capacitive(read_spectrum(N23 / f'V{k}.txt')); f = omega / (2 * np.pi)
        bands = [('full band', np.ones(len(f), bool), 20261124 + k)]
        if V in fs.index:
            bands.append(('our band', f <= fs.loc[V] * (1 + 1e-9), 20261124 + 10 * k))
        for band, m, seed in bands:
            a = lab_fit(omega[m], Z[m]); b, flags = joint_fit(omega[m], Z[m], a, seed)
            for fit, p in (('lab', a), ('joint', b)):
                rows.append(dict(V=V, band=band, fit=fit, band_from_Hz=f[m][0], points=int(m.sum()), **dict(zip(PARAMS, p)),
                                 residual_pct=rel_residual(omega[m], Z[m], p), flags=';'.join(flags) if fit == 'joint' else ''))
    return pd.DataFrame(rows)


def consistency(F):
    d = pd.read_excel(N23 / '20160912_C0_N2-3.xlsx'); st = {k: g.reset_index(drop=True) for k, g in d.groupby('Step_Index')}
    rows = []
    for V, k, kp, Tw in CASES:
        g, gp = st[k], st[kp]; dI = float(g.Current.median() - gp.Current.iloc[-1]); V0 = float(gp.Voltage.iloc[-1])
        t = g.Step_Time.values; m = t <= Tw + 1e-6; t = t[m]; dv = g.Voltage.values[m] - V0
        for (band, fit), q in F[np.isclose(F.V, V)].groupby(['band', 'fit']):
            pred = dI * step(t, q[PARAMS].iloc[0].values)
            rows.append(dict(V=V, step=k, current_A=round(dI, 1), window_s=Tw, band=band, fit=fit,
                             measured_end_mV=dv[-1] * 1e3, predicted_end_mV=pred[-1] * 1e3,
                             rms_error_pct=100 * np.sqrt(np.mean((pred - dv) ** 2)) / np.sqrt(np.mean(dv ** 2))))
    return pd.DataFrame(rows)


def at_100mHz(d):
    i = np.argmin(abs(d[:, 1] - 0.1))
    return -1 / (2 * np.pi * d[i, 1] * d[i, 3]), d[i, 2], d[i, 1]


if __name__ == '__main__':
    S01 = pd.read_csv(RESULTS / 's01_eis_fits.csv'); T = pd.read_csv(RESULTS / 's02_eis_parameters.csv')
    F = fit_n23(S01); F.to_csv(RESULTS / 's09_n23_fits.csv', index=False)
    C = consistency(F); C.to_csv(RESULTS / 's09_consistency.csv', index=False)

    c1 = T[T.carac == 1]; rows = []
    for V in (2.2, 3.0, 3.8):
        n = F[np.isclose(F.V, V) & (F.band == 'our band') & (F.fit == 'lab')].iloc[0]; b = c1[np.isclose(c1.V, V) & c1.use]
        for p, nv, bv in (('Rs+R1', n.Rs + n.R1, np.median(b.Rs_lab + b.R1_lab)), ('Q2', n.Q2, np.median(b.Q2_lab))):
            rows.append(dict(V=V, parameter=p, N23_25C=nv, median_B1_B8_C1_40C=bv, difference_pct=100 * (nv / bv - 1)))
    D = pd.DataFrame(rows); D.to_csv(RESULTS / 's09_n23_vs_40C.csv', index=False)

    ws = openpyxl.load_workbook(N23 / 'Capa_f_lot3.xlsx', data_only=True).active
    vals = {}
    for r in ws.iter_rows(values_only=True):
        if r[0] and str(r[0]).strip():
            cell = str(r[0]).strip()
        if r[1] in ('Cap_100m', 'Res_100m'):
            vals[(cell, r[1][0])] = dict(zip((2.2, 2.6, 3.0, 3.4, 3.8), map(float, r[2:7])))
    rows = []
    for V in (2.2, 3.0, 3.8):
        m = np.array([at_100mHz(read_spectrum(spectrum_path(c, 1, V)))[:2] for c in range(1, 9)])
        own = at_100mHz(read_spectrum(N23 / f'V{[k for k, v in N23_V.items() if v == V][0]}.txt'))
        for j, q in enumerate(('C', 'R')):
            med = float(np.median(m[:, j])); factor = vals[('N2-3', q)][V] / med; truth = vals[('N1-3', q)][V]
            rows.append(dict(V=V, quantity=q, N13_measured=truth, N23_measured=vals[('N2-3', q)][V], N23_from_its_EIS_file=own[j],
                             median_40C=med, factor_from_N23=factor,
                             error_uncorrected_pct=100 * abs(med / truth - 1), error_corrected_pct=100 * abs(med * factor / truth - 1)))
    X = pd.DataFrame(rows); X.to_csv(RESULTS / 's09_transfer_N13.csv', index=False)

    pd.set_option('display.width', 220)
    print(F.round(6).to_string(index=False)); print(C.round(2).to_string(index=False))
    print(D.round(2).to_string(index=False)); print(X.round(4).to_string(index=False))
