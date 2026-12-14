"""Step 23 - change of each fitted parameter from C1 to the last characterization with cycling data (Table of Section III-F).

Last characterization: C10 for B1-B6 (718,178 cycles), C8 for B7-B8 (187,508 cycles). Change = 100 (p_last / p_C1 - 1),
per cell, EIS voltage, parameter and fitting procedure; the paper reports the median over the cells of each window.

In : results/s02_eis_parameters.csv
Out: results/s23_param_change_C1_to_last.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import PARAMS, VOLTAGES, RESULTS, GROUP

if __name__ == '__main__':
    T = pd.read_csv(RESULTS / 's02_eis_parameters.csv')
    last = {c: (10 if c <= 6 else 8) for c in range(1, 9)}; rows = []
    for c in range(1, 9):
        for V in VOLTAGES:
            t = T[(T.cell == c) & np.isclose(T.V, V) & T.use].set_index('carac')
            if 1 not in t.index or last[c] not in t.index:
                continue
            n = t.loc[last[c], 'cycles_xlsx' if c >= 7 else 'cycles']
            for p in PARAMS:
                for fit in ('joint', 'lab'):
                    rows.append(dict(cell=c, win=GROUP[c], V=V, p=p, fit=fit, n=n,
                                     chg=100 * (t.loc[last[c], f'{p}_{fit}'] / t.loc[1, f'{p}_{fit}'] - 1)))
    D = pd.DataFrame(rows); D.to_csv(RESULTS / 's23_param_change_C1_to_last.csv', index=False)
    print(D[D.fit == 'joint'].groupby(['p', 'V', 'win']).chg.median().unstack('win').round(1).to_string())
