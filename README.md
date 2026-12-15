# Predicting the equivalent-circuit parameters of aging lithium-ion capacitors from cycling voltage
 
Code and data for the paper *Predicting the Equivalent-Circuit Parameters of Aging Lithium-Ion Capacitors from
Cycling Voltage*.
 
Eight lithium-ion capacitors (B1–B8) were cycled at ±100 A and 40 °C in three voltage windows (F1 2.2–3.0 V,
F2 3.0–3.8 V, F3 2.2–3.8 V), with impedance spectra (EIS) at 2.2, 3.0 and 3.8 V at each characterization. This
code fits a six-parameter equivalent circuit to every spectrum, measures a "sub-cycle capacitance" from 2 s of each
charge, and uses Gaussian-process regression to predict the circuit parameters from it, with leave-one-cell-out
validation, a test at 25 °C and a forecasting test.
 
Running the pipeline regenerates every number, table and figure of the paper, and ends by checking all of them
against the text (`results/paper_numbers.md`).
 
## Quick start
 
Requires Python 3.10 or later.
 
```bash
pip install -r requirements.txt
python run_all.py
```
 
`run_all.py` works on Windows, macOS and Linux (`bash run_all.sh` does the same on macOS and Linux). A full run takes
about 1.5–2 hours on 2 cores. To use more cores, set `LIC_JOBS` first:
 
```bash
# Windows PowerShell
$env:LIC_JOBS = 8
# macOS / Linux
export LIC_JOBS=8
```
 
Other options:
 
```bash
python run_all.py --list        # show all steps and what each produces
python run_all.py --only s24    # run one step (here: the check of every number in the paper)
python run_all.py --from s19    # resume from a step
```
 
`requirements.txt` pins the exact versions used for the paper (run with Python 3.13). If they will not install on
your Python version, `pip install numpy pandas scipy scikit-learn matplotlib openpyxl pyarrow` gives a working
environment; numbers may then differ in the last digit.
 
`results/` already contains the outputs of the run used for the paper, so you can inspect them without running
anything. `results/cache_s19/` and `results/cache_s22/` hold finished model fits that let steps 19 and 22 resume;
delete them to recompute everything from scratch.
 
## What you get
 
| File | Content |
|---|---|
| `results/paper_numbers.md` | every number quoted in the paper, next to its recomputed value (`ok` / `CHECK`) |
| `results/paper_tables.tex` | the rows of the results tables, ready to paste into LaTeX |
| `figures/fig1_nyquist.png` … `fig5_25C.png` | the five figures of the paper |
| `results/*.csv` | the intermediate results behind each section (see the table below) |
 
## Where each part of the paper comes from
 
| Paper | Step | Main output in `results/` |
|---|---|---|
| II-E: N2-3 C0 current steps vs the fitted circuits | `s09_25C` | `s09_consistency.csv` |
| III-A: screening of the spectra (258 spectra, 5 removed) | `s01_fit_eis`, `s02_eis_table` | `s02_eis_parameters.csv` |
| III-B: capacitive region and common bands (54/33/19 Hz) | `s01_fit_eis` | `s01_common_band.json`, `s01_band_effect.csv` |
| III-C: laboratory (MATLAB-like) and joint fits | `s01`, `s02` | `s01_eis_fits.csv`, `s02_fit_quality.csv` |
| III-D, Table II: measurement noise and trajectory scatter | `s04_noise_floor` | `s04_sigma.csv`, `s04_noise_floor.csv`, `s04_trajectory_scatter.csv` |
| III-E: identifiability of R1 | `s18_25C_correction` | `s18_R1_identifiability_40C.csv`, `s18_temperature_correction.csv` |
| III-F, Table III: change of each parameter with aging | `s23_param_change` | `s23_param_change_C1_to_last.csv` |
| IV-A, Fig. 2: sub-cycle inputs (62 rows) | `stage0b_raw_voltage/`, `s03_subcycle_inputs` | `s03_inputs_subcycle.csv` |
| IV-B to IV-D, V-A, V-B, Tables IV–V, Fig. 4: models, baselines, validation | `s19_pooled_voltage` | `s19_bootstrap.csv`, `s19_paired.csv`, `s19_per_parameter.csv` |
| V-C, Fig. 3: single model vs separate models per voltage | `s05_benchmark`, `s19` | `s05_predictions.csv`, `s19_paired.csv` |
| V-D, Fig. 5: test at 25 °C and temperature correction | `s16_25C_prediction`, `s20_25C_pooled` | `s16_n23_subcycle.csv`, `s20_n23_pooled_predictions.csv` |
| V-E, Table VI: forecasting the next characterization | `s22_forecast_pooled` | `s22_forecast_summary.csv` |
| VI: Cramér–Rao bound vs logging interval | `s07_logging_rate` | `s07_crb.csv` |
| Figs. 1–5 | `s21_paper_figures` | `figures/` |
| Check of every number | `s24_paper_numbers` | `paper_numbers.md`, `paper_tables.tex` |
 
## Repository layout
 
```
run_all.py, run_all.sh     run the whole pipeline
requirements.txt           pinned package versions
steps/                     one script per analysis step (s01 ... s24)
lib/                       shared code
  config.py                paths, cells, voltages, exclusions, seeds, number of cores
  eis.py                   reading the EIS exports, common band, laboratory and joint fits
  checkpoint1_ecm_fit.py   the fit implementations
  kk.py                    linear Kramers–Kronig test
  gp.py                    Gaussian-process regression (ARD kernel x window kernel + noise; 11 starts, 5 seeds)
  td.py                    time-domain step response of the circuit
inputs/                    the data (see below)
stage0b_raw_voltage/       sub-cycle inputs from the raw cycling voltage
stage0_cycler_to_per_cycle/  earlier code that made inputs/per_cycle/ (not rerun)
matlab_check/              comparison of the laboratory fit with the original MATLAB routine
extra/                     analyses from earlier drafts, not in the paper and not run
results/, figures/         outputs
```
 
## Data (`inputs/`)
 
| Folder | Content |
|---|---|
| `eis_40C/` | EIS exports of B1–B8 at 40 °C, `B<cell>_C<characterization>_V<1,3,5>.txt` (V1/V3/V5 = 2.2/3.0/3.8 V), and the cycle counts at each characterization |
| `N2-3/` | the two cells at 25 °C: N2-3 spectra (`V1.txt`–`V5.txt`) and C0 test; N1-3 and N2-3 values at 100 mHz (`Capa_f_lot3.xlsx`) |
| `per_cycle/` | per-cycle summaries of the cycling (0.1 V bands), used only for the comparison in IV-A |
| `raw_subcycle/` | cycle numbers matched to the raw cycling records, and the sub-cycle inputs used in the paper |
 
To keep the data elsewhere, set `LIC_INPUTS` to that folder (same layout).
 
## Sub-cycle inputs from the raw voltage (optional)
 
The raw cycling file (`workspace14october2022V1.mat`, 2.2 GB) is not included. With it, the inputs of Section IV-A
can be rebuilt from scratch:
 
```bash
python stage0b_raw_voltage/extract.py path/to/workspace14october2022V1.mat derived
python stage0b_raw_voltage/build_per_cycle.py derived
python run_all.py
```
 
`extract.py` takes, for every cycle, the voltage samples around the first crossing of the threshold V0 (2.6 V F1,
3.4 V F2, 2.7 V F3); `build_per_cycle.py` computes C_sub = 100 A × 2 s / (Vmax − Vmin) for each cycle and prints
the share of valid cycles and of cycles logged at 1 s; `run_all.py` then averages over the 1000 cycles before each
characterization and runs `stage0b_raw_voltage/check_stage0b.py`, which should print `SAME` (identical to the
inputs used in the paper). Without the raw file, `run_all.py` uses the published inputs in `inputs/raw_subcycle/`.
 
Note: `extract.py` was rewritten after the analysis and tested on simulated data; check that `check_stage0b.py`
prints `SAME` on its first run with the real file.
 
## MATLAB comparison
 
`matlab_check/` holds ten spectra and the original laboratory routine. In MATLAB, run `run_check.m`; then
`python matlab_check/compare.py` compares its parameters with the Python port in `lib/eis.py`.
 
## Citation
 
If you use this code or data, please cite the paper (reference to be added on publication) and the accelerated
aging campaign it builds on:
 
N. El Ghossein, A. Sari and P. Venet, "Accelerated cycle aging tests applied to lithium-ion capacitors," in *Proc.
IEEE Vehicle Power and Propulsion Conf. (VPPC)*, 2017, pp. 1–5, doi:10.1109/VPPC.2017.8331032.
 
