"""Paths and fixed settings shared by every step.

The input folder defaults to inputs/ inside the package. To keep the data elsewhere,
set the environment variable LIC_INPUTS to that folder (same layout as inputs/).
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
INPUTS = Path(os.environ.get('LIC_INPUTS', ROOT / 'inputs'))
RESULTS = ROOT / 'results'
FIGURES = ROOT / 'figures'
RESULTS.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)

# raw EIS of B1-B8 at 40 C, as exported by the potentiostat (B<cell>_C<carac>_V<1|3|5>.txt)
EIS_40C = INPUTS / 'eis_40C'
EIS_FOLDERS = [EIS_40C / 'Carac1_2_3_4_5_6_7_8_9_10_11', EIS_40C / 'Carac1_2_3_4_5_6_7_8_9_10_11_12_13_14']
CYCLE_NUMBERS_XLSX = EIS_40C / 'Cycle numbers-Carac.xlsx'
# per-cycle cycling features (one row per cycle), written by stage0_cycler_to_per_cycle/src/phase4_features.py
PER_CYCLE = INPUTS / 'per_cycle'
# N2-3 / N1-3 (25 C): EIS V1-V5.txt, C0 charge/discharge test, 100 mHz values of N1-3 and N2-3
N23 = INPUTS / 'N2-3'

CELLS = range(1, 9)
GROUP = {1: 'F1', 2: 'F1', 3: 'F1', 4: 'F2', 5: 'F2', 6: 'F2', 7: 'F3', 8: 'F3'}
WINDOWS = ['F1', 'F2', 'F3']
V_CODE = {1: 2.2, 3: 3.0, 5: 3.8}          # file suffix V1/V3/V5 -> EIS voltage
CODE_V = {v: k for k, v in V_CODE.items()}
VOLTAGES = (2.2, 3.0, 3.8)
PARAMS = ['Rs', 'R1', 'Q1', 'gamma1', 'Q2', 'gamma2']
LOG_PARAMS = {'Rs', 'R1', 'Q1', 'Q2'}      # modelled on a log scale
FITS = ('lab', 'joint')
SEED = 20261013                             # joint-fit seed = SEED + cell*100000 + carac*100 + v_code
EXCLUDED_CARAC = {9}                        # C9: right after the three-month rest (sensitivity run in step 13)
# Outlier rule for whole spectra (step 1): a spectrum is left out when the mean relative residual of BOTH fits over its
# own capacitive part is an outlier at its voltage: modified z-score of log(residual) > 3.5 (Iglewicz & Hoaglin),
# z = (x - median) / (1.4826 * MAD). Requiring both fits flags problems of the measurement, not of one fitting method.
OUTLIER_Z = 3.5
# ... or when Rs (both fits) is more than RS_JUMP (relative) away from the cell's own median Rs at that voltage: a
# contact or cable change shifts the whole spectrum without spoiling the fit. Every kept spectrum is within 10 %, so any
# threshold between about 15 % and 170 % gives the same result.
RS_JUMP = 0.5
# files whose voltage label is wrong (checked from the capacitance at 10 mHz against C8 and C10):
# B7 C9 'V1' holds the 3.0 V spectrum and 'V3' the 2.2 V one
SWAPPED_FILES = {(7, 9, 2.2): 3.0, (7, 9, 3.0): 2.2}
GP_SEEDS = (0, 1, 2, 3, 4)                  # predictions are averaged over these GP seeds (10 restarts each)
N_JOBS = int(os.environ.get('LIC_JOBS', '2'))
# exact reproducibility: one BLAS thread per process
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')
