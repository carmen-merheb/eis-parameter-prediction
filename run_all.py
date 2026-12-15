"""Reproduce every number, table and figure of the paper (same steps as run_all.sh, but works on Windows too).

    python run_all.py                 run everything (about 1.5-2 h on 2 cores)
    python run_all.py --list          show the steps
    python run_all.py --from s19      start at a step (earlier outputs must already be in results/)
    python run_all.py --only s24      run one step

Set LIC_JOBS=8 (Windows: set LIC_JOBS=8) to use more cores.
"""
import argparse, os, shutil, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RAW = ROOT / 'inputs' / 'raw_subcycle'

STEPS = [  # (name, script, what it makes)
    ('s01', 'steps/s01_fit_eis.py', 'III-A to III-C: screening, common bands, laboratory and joint fits'),
    ('s02', 'steps/s02_eis_table.py', 'III-A, III-C: parameter table, lab vs joint differences'),
    ('s03', 'steps/s03_subcycle_inputs.py', 'IV-A: inputs rebuilt from 0.1 V band summaries (comparison only)'),
    ('s03b', None, 'IV-A: sub-cycle inputs from the raw voltage (or the published ones)'),
    ('s04', 'steps/s04_noise_floor.py', 'III-D, Table II: noise and trajectory scatter'),
    ('s05', 'steps/s05_benchmark.py', 'V-C, Fig. 3: separate models per voltage and baselines'),
    ('s07', 'steps/s07_logging_rate.py', 'VI: Cramer-Rao bound against logging interval'),
    ('s09', 'steps/s09_25C.py', 'II-E: N2-3 fits and C0 check; N1-3 100 mHz values'),
    ('s16', 'steps/s16_25C_prediction.py', 'V-D: N2-3 sub-cycle capacitance; separate models at 25 C'),
    ('s18', 'steps/s18_25C_correction.py', 'III-E: R1 identifiability at 40 C and for N2-3'),
    ('s19', 'steps/s19_pooled_voltage.py', 'V-A to V-C, Tables IV-V: single model across voltages'),
    ('s20', 'steps/s20_25C_pooled.py', 'V-D: single model at 25 C with the N1-3 factor'),
    ('s22', 'steps/s22_forecast_pooled.py', 'V-E, Table VI: forecasting'),
    ('s23', 'steps/s23_param_change.py', 'III-F, Table III: change of each parameter with aging'),
    ('s21', 'steps/s21_paper_figures.py', 'Figs. 1-5'),
    ('s24', 'steps/s24_paper_numbers.py', 'every number in the paper, recomputed -> results/paper_numbers.md'),
]


def run(script):
    print(f'=== {script}', flush=True)
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONHASHSEED='0')
    r = subprocess.run([sys.executable, str(ROOT / script)], cwd=ROOT, env=env)
    if r.returncode:
        sys.exit(f'{script} failed (exit code {r.returncode}); fix the error above, then rerun with --from')


def step_s03b():
    shutil.copy(ROOT / 'results' / 's03_inputs_subcycle.csv', ROOT / 'results' / 's03_inputs_subcycle_rebuilt.csv')
    if (RAW / 'raw_subcycle_per_cycle.parquet').exists():
        run('stage0b_raw_voltage/build_inputs.py')
        run('stage0b_raw_voltage/check_stage0b.py')
    else:
        print('=== no raw per-cycle file: using the published raw-voltage inputs')
        shutil.copy(RAW / 's03_inputs_subcycle_published.csv', ROOT / 'results' / 's03_inputs_subcycle.csv')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', action='store_true', help='show the steps and exit')
    ap.add_argument('--from', dest='start', help='first step to run, e.g. s19')
    ap.add_argument('--only', help='run a single step, e.g. s24')
    a = ap.parse_args()
    names = [s[0] for s in STEPS]
    if a.list:
        for n, sc, what in STEPS:
            print(f'{n:5s} {sc or "(copy/build inputs)":36s} {what}')
        sys.exit()
    for opt in (a.start, a.only):
        if opt and opt not in names:
            sys.exit(f'unknown step {opt}; choose from {", ".join(names)}')
    todo = [s for s in STEPS if (a.only is None or s[0] == a.only)]
    if a.start:
        todo = todo[names.index(a.start):]
    (ROOT / 'results').mkdir(exist_ok=True)
    for n, sc, _ in todo:
        step_s03b() if n == 's03b' else run(sc)
    print('done. Numbers: results/paper_numbers.md   Tables: results/paper_tables.tex   Figures: figures/')
