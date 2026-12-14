"""Compares the MATLAB results (matlab_results.csv, from run_check.m) with the Python lab fit and its tight variant
on the same ten spectra (their own capacitive part). Run from this folder after run_check.m."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from eis import lab_fit, lab_fit_tight

P = ['Rs', 'R1', 'Q1', 'gamma1', 'Q2', 'gamma2']
M = pd.read_csv('matlab_results.csv'); rows = []
for r in M.itertuples():
    d = pd.read_csv(f'{r.spectrum}.csv'); om = d.omega.values; Z = d.ReZ.values + 1j * d.ImZ.values
    m = np.array([getattr(r, p) for p in P])
    for name, fun in (('python lab_fit', lab_fit), ('python lab_fit_tight', lab_fit_tight)):
        rows.append(dict(spectrum=r.spectrum, version=name, **dict(zip(P, 100 * np.abs(fun(om, Z) / m - 1)))))
R = pd.DataFrame(rows); R.to_csv('comparison.csv', index=False)
print('|Python / MATLAB - 1| (%), maximum over the ten spectra:')
print(R.groupby('version')[P].max().to_string())
