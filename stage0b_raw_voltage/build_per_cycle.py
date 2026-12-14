"""Stage 0b, step 2: the 2 s sub-cycle values of every cycle, from the raw-voltage windows written by extract.py.

Usage: python build_per_cycle.py <folder with raw_cycles_B1..8.npz>
Out:   inputs/raw_subcycle/raw_subcycle_per_cycle.parquet (one row per cycle and cell)

Per cycle: the logging interval dt (0.5 s if the charge has at least `thr` samples, else 1 s); Vmin = the first sample
at or above V0; Vmax = the sample 2 s later (4 samples at 0.5 s, 2 at 1 s); C_sub = 100 A x 2 s / (Vmax - Vmin).
Prints, per cell, the share of valid cycles and of cycles logged at 1 s (Section IV-A: 99.6-99.96 % and 45-47 %).
"""
import sys, pathlib
import numpy as np, pandas as pd

D = pathlib.Path(sys.argv[1])
OUT = pathlib.Path(__file__).resolve().parents[1] / 'inputs' / 'raw_subcycle' / 'raw_subcycle_per_cycle.parquet'
I, DT = 100.0, 2.0
parts = []
for c in range(1, 9):
    z = np.load(D / f'raw_cycles_B{c}.npz')
    win = z['win'].astype(float) / 1e4
    nch = z['ncharge'].astype(int); valid = z['valid'].astype(bool)
    dt = np.where(nch >= int(z['thr']), 0.5, 1.0)
    k = np.where(dt == 0.5, 4, 2)                       # samples in 2 s
    r = np.arange(len(nch))
    vmin, vmax = win[:, 1], win[r, 1 + k]
    C = np.where(valid, I * DT / np.maximum(vmax - vmin, 1e-6), np.nan)
    parts.append(pd.DataFrame(dict(cell=c, cycle=r, ncharge=nch, dt=dt, flag=z['flag'], valid=valid,
                                   Vmin_cross=vmin, Vmax_2s=vmax, C_sub=C)))
A = pd.concat(parts, ignore_index=True)
OUT.parent.mkdir(parents=True, exist_ok=True); A.to_parquet(OUT, index=False)
print(A.groupby('cell').agg(cycles=('cycle', 'size'), valid_pct=('valid', lambda x: 100 * x.mean()),
                            logged_1s_pct=('dt', lambda x: 100 * (x == 1.0).mean())).round(2).to_string())
