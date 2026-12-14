"""Step 3 - the 2 s sub-cycle capacitance before every characterization (model input S), and a summary of the
cycling data (Section 2).

Sub-cycle (following the earlier paper, p. 6): a 2 s window on the 100 A charge ramp starting at Vmin,
C_sub = 100 A x 2 s / (Vmax - Vmin). One start voltage per cycling window: 2.6 V (F1), 3.4 V (F2), 2.7 V (F3).
The raw voltage is not in the per-cycle data, so the sub-cycle is rebuilt from the charge capacitance of each 0.1 V band
(columns charge_Cbin_2p6_F ... = 100 A / slope of the charge ramp inside 2.55-2.65 V, ...):
  1. take the 1000 cycles before the characterization (valid cycles only);
  2. average each band's capacitance over them (at least 100 cycles with a value);
  3. treat the ramp as straight inside a band: the time to cross the rest of the first band is t1 = 0.05 x C_band1 / 100,
     so Vmax = Vmin + 0.05 + (2 - t1) x 100 / C_band2   (or Vmin + 2 x 100 / C_band1 when one band is enough, as for F3);
  4. C_sub = 200 / (Vmax - Vmin).
Characterization cycle on the cycling data's own scale: MATLAB count for B1-B6; spreadsheet count for B7-B8 (their
per-cycle data use that scale). C1 has no cycling before it, so rows start at C2.

In : inputs/per_cycle/cycle_features_B<cell>_native.parquet, results/s02_eis_parameters.csv
Out: results/s03_inputs_subcycle.csv   cell, group, carac, cycles used, Vmin, Vmax, C (F), n_cycles
     results/s03_cycling_summary.csv   blocks of logged cycles per cell, half-cycle duration and logging interval
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import PER_CYCLE, GROUP, RESULTS

I_CYCLING, SUB_DT, BAND_HALF, WINDOW, MIN_CYCLES = 100.0, 2.0, 0.05, 1000, 100
SUBCYCLE = {'F1': (2.6, '2p6', '2p7'), 'F2': (3.4, '3p4', '3p5'), 'F3': (2.7, '2p7', None)}


def per_cycle(cell):
    f = pd.read_parquet(PER_CYCLE / f'cycle_features_B{cell}_native.parquet')
    return f, f[f.feature_valid]


def subcycle(rows, group):
    v0, b1, b2 = SUBCYCLE[group]
    s1 = rows[f'charge_Cbin_{b1}_F'].dropna()
    s2 = rows[f'charge_Cbin_{b2}_F'].dropna() if b2 else None
    if len(s1) < MIN_CYCLES or (b2 and len(s2) < MIN_CYCLES):
        return None
    c1 = float(s1.mean()); t1 = BAND_HALF * c1 / I_CYCLING
    if b2 is None or t1 >= SUB_DT:
        vmax = v0 + SUB_DT * I_CYCLING / c1
    else:
        vmax = v0 + BAND_HALF + (SUB_DT - t1) * I_CYCLING / float(s2.mean())
    return v0, vmax, I_CYCLING * SUB_DT / (vmax - v0), min(len(s1), len(s2) if b2 else len(s1))


def char_cycle(T, cell, carac):
    r = T[(T.cell == cell) & (T.carac == carac)].iloc[0]
    return float(r.cycles_xlsx if cell >= 7 else r.cycles)


def blocks(idx, gap=1000):
    """Runs of logged cycles, gaps of up to 1000 cycles bridged."""
    idx = np.sort(idx); cut = np.flatnonzero(np.diff(idx) > gap)
    return [(idx[a], idx[b]) for a, b in zip(np.r_[0, cut + 1], np.r_[cut, len(idx) - 1])]


if __name__ == '__main__':
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv')
    rows, summary = [], []
    for c in range(1, 9):
        g = GROUP[c]; allc, f = per_cycle(c)
        for k in sorted(T[T.cell == c].carac.unique()):
            if k < 2:
                continue
            n = char_cycle(T, c, k)
            w = f[(f.cycle_idx > n - WINDOW) & (f.cycle_idx <= n)]
            s = subcycle(w, g) if len(w) else None
            if s is None:
                continue
            rows.append(dict(cell=c, group=g, carac=int(k), window=f'{int(w.cycle_idx.min()):,}-{int(w.cycle_idx.max()):,}',
                             Vmin=s[0], Vmax=s[1], C=s[2], n_cycles=s[3]))
        b = blocks(allc.cycle_idx.values)
        early, late = f[f.cycle_idx < 3141], f[f.cycle_idx > 3141]
        summary.append(dict(cell=c, group=g, cycles_logged=len(allc), valid_cycles=len(f), n_blocks=len(b),
                            median_block_length=float(np.median([e - s + 1 for s, e in b])),
                            min_block_length=min(e - s + 1 for s, e in b), max_block_length=max(e - s + 1 for s, e in b),
                            half_cycle_before_3141_s=early.charge_duration_s.median(),
                            half_cycle_after_3141_s=late.charge_duration_s.median(),
                            logging_intervals_s=';'.join(sorted({f'{x:g}' for x in np.round(f._native_dt_min_s, 2)}))))
    d = pd.DataFrame(rows); d.to_csv(RESULTS / 's03_inputs_subcycle.csv', index=False)
    S = pd.DataFrame(summary); S.to_csv(RESULTS / 's03_cycling_summary.csv', index=False)
    print(f'{len(d)} sub-cycle rows ->', RESULTS / 's03_inputs_subcycle.csv')
    print(S.round(2).to_string(index=False))
