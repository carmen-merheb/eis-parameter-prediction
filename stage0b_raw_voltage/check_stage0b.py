"""Compare the sub-cycle inputs just rebuilt from the raw voltage (results/s03_inputs_subcycle.csv) with the ones used
for the paper (inputs/raw_subcycle/s03_inputs_subcycle_published.csv). Run after build_inputs.py.
"""
import pathlib, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[1]
new = pd.read_csv(ROOT / 'results' / 's03_inputs_subcycle.csv')
old = pd.read_csv(ROOT / 'inputs' / 'raw_subcycle' / 's03_inputs_subcycle_published.csv')
m = old.merge(new, on=['cell', 'carac'], how='outer', suffixes=('_paper', '_new'), indicator=True)
print('rows: paper', len(old), ' new', len(new), ' in both', int((m._merge == 'both').sum()))
b = m[m._merge == 'both']
d = 100 * (b.C_new / b.C_paper - 1)
print(f'capacitance difference: median {d.abs().median():.3f} %, largest {d.abs().max():.3f} %')
print(f'valid cycles per window: paper {old.n_cycles.min()}-{old.n_cycles.max()}, new {new.n_cycles.min()}-{new.n_cycles.max()}')
print('SAME' if d.abs().max() < 0.01 and len(old) == len(new) == len(b) else 'DIFFERENT: see the rows below')
if d.abs().max() >= 0.01:
    print(b.assign(diff_pct=d)[['cell', 'carac', 'C_paper', 'C_new', 'n_cycles_paper', 'n_cycles_new', 'diff_pct']].round(3).to_string(index=False))
