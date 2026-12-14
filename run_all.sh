#!/usr/bin/env bash
# Reproduces every number, table and figure of the paper.
#   pip install -r requirements.txt
#   bash run_all.sh                 # about 1.5-2 h on 2 cores; LIC_JOBS=8 bash run_all.sh to use more cores
# Last step writes results/paper_numbers.md (each number in the paper next to its recomputed value)
# and results/paper_tables.tex (the rows of the results tables).
#
# Sub-cycle inputs (Section IV-A): measured from the raw cycling voltage by stage0b_raw_voltage/ (see README).
# extract.py needs the laboratory's 2.2 GB .mat file and is run once, by hand, on the PC that holds it:
#   python stage0b_raw_voltage/extract.py <workspace14october2022V1.mat> <folder>
#   python stage0b_raw_voltage/build_per_cycle.py <folder>
# This script then builds the inputs from inputs/raw_subcycle/raw_subcycle_per_cycle.parquet. Without that file it
# uses the inputs measured for the paper (inputs/raw_subcycle/s03_inputs_subcycle_published.csv).
set -e
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
run() { echo "=== $1"; python "$1"; }

run steps/s01_fit_eis.py              # III-A, III-B, III-C: screening, common band, laboratory and joint fits
run steps/s02_eis_table.py            # III-A, III-C: parameter table, cycle counts, lab vs joint differences
run steps/s03_subcycle_inputs.py      # IV-A: inputs rebuilt from the 0.1 V band summaries (for the comparison only)
cp results/s03_inputs_subcycle.csv results/s03_inputs_subcycle_rebuilt.csv
if [ -f inputs/raw_subcycle/raw_subcycle_per_cycle.parquet ]; then
  run stage0b_raw_voltage/build_inputs.py   # IV-A: inputs measured from the raw voltage (used from here on)
  run stage0b_raw_voltage/check_stage0b.py  # same as the paper's inputs?
else
  echo "=== no raw per-cycle file: using the published raw-voltage inputs"
  cp inputs/raw_subcycle/s03_inputs_subcycle_published.csv results/s03_inputs_subcycle.csv
fi
run steps/s04_noise_floor.py          # III-D, Table noise
run steps/s05_benchmark.py            # separate models per voltage (for V-C and Fig. 3) and the baselines
run steps/s07_logging_rate.py         # VI: Cramer-Rao bound against the logging interval
run steps/s09_25C.py                  # II-E: N2-3 fits and C0 check; N1-3 100 mHz values
run steps/s16_25C_prediction.py       # V-D: N2-3 sub-cycle capacitance; separate models at 25 C
run steps/s18_25C_correction.py       # III-E: R1 profiles at 40 C and for N2-3
run steps/s19_pooled_voltage.py       # V-A, V-B, V-C: single model across voltages, Tables comparison and paired
run steps/s20_25C_pooled.py           # V-D: single model at 25 C with the N1-3 factor
run steps/s22_forecast_pooled.py      # V-E: forecasting, Table forecast
run steps/s23_param_change.py         # III-F: Table aging
run steps/s21_paper_figures.py        # Figs. 1-5
run steps/s24_paper_numbers.py        # every number in the paper, recomputed
