"""Stage 0b, step 3: the sub-cycle inputs of each characterization, from the raw-voltage per-cycle values.

For each cell and characterization (C2 onward, C9 included), the window is the 1000 cycles before the
characterization, (n - 1000, n], on the cycle count n of step 2 (cycler count for B1-B6, spreadsheet count for B7-B8,
the scale of the per-cycle data). Those cycle numbers are mapped to rows of the raw Peaks table with
inputs/raw_subcycle/cycle_map_old_to_raw.parquet (made by matching each cycle's charge-start sample to the raw
charge-start index, within 3 samples). Vmin, Vmax 2 s later and C are averaged over the valid cycles of the window.

In : inputs/raw_subcycle/raw_subcycle_per_cycle.parquet (build_per_cycle.py), cycle_map_old_to_raw.parquet
Out: results/s03_inputs_subcycle.csv (C2 onward, C9 left out, as used by steps 5-17), results/s03_inputs_subcycle_C9_raw.csv
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'lib')); sys.path.insert(0, str(ROOT / 'steps'))
import pandas as pd
from config import GROUP, INPUTS, RESULTS
from s02_eis_table import matlab_counts, spreadsheet_counts, cycles

WINDOW = 1000

if __name__ == '__main__':
    M = pd.read_parquet(INPUTS / 'raw_subcycle' / 'cycle_map_old_to_raw.parquet')
    R = pd.read_parquet(INPUTS / 'raw_subcycle' / 'raw_subcycle_per_cycle.parquet')
    mat, xls = matlab_counts(), spreadsheet_counts(); rows = []
    for c in range(1, 9):
        for carac in range(2, 15):
            try:
                n, x, _ = cycles(c, carac, mat, xls)
            except Exception:
                continue
            n = x if c >= 7 else n
            m = M[(M.cell == c) & (M.cycle_idx > n - WINDOW) & (M.cycle_idx <= n)]
            r = R[(R.cell == c) & R.cycle.isin(m.raw_row) & R.valid]
            if len(r) == 0:
                continue
            rows.append(dict(cell=c, group=GROUP[c], carac=carac,
                             window=f'{int(m.cycle_idx.min()):,}–{int(m.cycle_idx.max()):,}',
                             Vmin=r.Vmin_cross.mean(), Vmax=r.Vmax_2s.mean(), C=r.C_sub.mean(), n_cycles=len(r)))
    D = pd.DataFrame(rows)
    D[D.carac != 9].to_csv(RESULTS / 's03_inputs_subcycle.csv', index=False)
    D[D.carac == 9].to_csv(RESULTS / 's03_inputs_subcycle_C9_raw.csv', index=False)
    print(D.groupby('cell').carac.apply(list))
