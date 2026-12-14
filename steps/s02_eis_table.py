"""Step 2 - the EIS parameter table used by every model, plus the fit-quality numbers of Sections 2-3.

Cycle counts at each characterization:
  * MATLAB counts (the cycler's own count) from the laboratory's Comparaison.m (Nb_cycles12 for B1-B6, Nb_cycles3 for
    B7-B8, C1-C11);
  * spreadsheet counts from 'Cycle numbers-Carac.xlsx' (C1-C14);
  * B7-B8 C12-C14 have no MATLAB count: MATLAB C11 + (spreadsheet Ck - spreadsheet C11).
Spectra left out (use = False): those flagged by the outlier rule of step 1.

In : results/s01_eis_fits.csv, inputs/eis_40C/Carac1_..._11/Comparaison.m, inputs/eis_40C/Cycle numbers-Carac.xlsx
Out: results/s02_eis_parameters.csv     one row per spectrum (cell, carac, V, *_lab, *_joint, cycles, cycles_xlsx, use)
     results/s02_fit_quality.csv        fit residuals and lab-vs-joint disagreement per voltage and parameter
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import re
import numpy as np, pandas as pd, openpyxl
from config import EIS_FOLDERS, CYCLE_NUMBERS_XLSX, GROUP, PARAMS, RESULTS


def matlab_counts():
    text = (EIS_FOLDERS[0] / 'Comparaison.m').read_text(encoding='latin-1')
    get = lambda name: [float(x) for x in re.search(name + r'\s*=\s*\[([^\]]*)\]', text).group(1).split()]
    return {'F12': get('Nb_cycles12'), 'F3': get('Nb_cycles3')}          # C1..C11 (C9 included)


def spreadsheet_counts():
    ws = openpyxl.load_workbook(CYCLE_NUMBERS_XLSX, data_only=True).active
    rows = [r for r in ws.iter_rows(values_only=True) if r[0] and str(r[0]).startswith('B')]
    return {'F12': [float(x) for x in rows[0][1:] if x is not None], 'F3': [float(x) for x in rows[1][1:] if x is not None]}


def cycles(cell, carac, mat, xls):
    key = 'F3' if cell >= 7 else 'F12'
    x = xls[key][carac - 1]
    if carac <= len(mat[key]):
        return mat[key][carac - 1], x, 'matlab'
    return mat[key][10] + (x - xls[key][10]), x, 'estimated_from_spreadsheet_increments'


if __name__ == '__main__':
    F = pd.read_csv(RESULTS / 's01_eis_fits.csv')
    mat, xls = matlab_counts(), spreadsheet_counts()
    cyc = [cycles(c, k, mat, xls) for c, k in zip(F.cell, F.carac)]
    F['cycles'] = [x[0] for x in cyc]; F['cycles_xlsx'] = [x[1] for x in cyc]; F['cycles_source'] = [x[2] for x in cyc]
    F['group'] = F.cell.map(GROUP)
    F['phase'] = np.where(F.carac < 9, 'before_rest', 'after_rest')
    O = pd.read_csv(RESULTS / 's01_eis_fits_ownband.csv')[['cell', 'carac', 'V', 'outlier_residual', 'outlier_rs_jump']]
    F = F.merge(O, on=['cell', 'carac', 'V'])
    F['note'] = np.where(F.outlier_residual, 'outlier rule (step 1): residual of both fits an outlier at this voltage',
                         np.where(F.outlier_rs_jump, 'outlier rule (step 1): Rs jump of more than 50 % from the cell median', ''))
    F['use'] = ~F.outlier
    cols = ['cell', 'carac', 'V'] + [f'{p}_lab' for p in PARAMS] + [f'{p}_joint' for p in PARAMS] + [f'{p}_labtight' for p in PARAMS] + \
           ['cycles', 'cycles_xlsx', 'cycles_source', 'group', 'phase', 'note', 'use']
    F[cols].to_csv(RESULTS / 's02_eis_parameters.csv', index=False)

    # Section 2-3 numbers
    U = F[F.use]
    rows = []
    for V, q in U.groupby('V'):
        for p in PARAMS:
            d = 100 * np.abs(q[f'{p}_joint'] / q[f'{p}_lab'] - 1)
            rows.append(dict(V=V, parameter=p, median_lab_joint_difference_pct=d.median(), max_lab_joint_difference_pct=d.max()))
    Q = pd.DataFrame(rows); Q.to_csv(RESULTS / 's02_fit_quality.csv', index=False)
    four = Q[Q.parameter.isin(['R1', 'Q1', 'gamma1', 'gamma2'])].median_lab_joint_difference_pct
    print(f'characterizations: {F.groupby(["cell", "carac"]).ngroups}, spectra: {len(F)} ({(~F.use).sum()} left out)')
    print(f'points per spectrum: {F.n_total.min()}-{F.n_total.max()}; own capacitive part starts at '
          f'{F.f_start_Hz.min():.0f}-{F.f_start_Hz.max():.0f} Hz; common band: {F.n_points.min()}-{F.n_points.max()} points')
    print(f'median relative residual: lab {U.residual_lab_pct.median():.2f} %, joint {U.residual_joint_pct.median():.2f} %')
    print(f'lab vs joint, R1 Q1 gamma1 gamma2 (median over spectra, per voltage): {four.min():.0f}-{four.max():.0f} %')
    print(Q.round(2).to_string(index=False))
