# Stage 0: from the cycler's raw voltage records to the per-cycle features

This is the earlier (Checkpoint 1) code that produced `inputs/per_cycle/cycle_features_B<cell>_native.parquet`.
It needs the laboratory's raw cycling records (the large MATLAB file and the `cleanB1.npy` ... `cleanB8.npy` arrays
exported from it), which are not part of this package, so the main pipeline starts from its output.
The files here are unchanged copies; they were run on the machine that holds the raw records.

Order, from a project folder that holds `data/` (the NPY arrays) and the three policy files of this folder:

```bash
python src/io_mat.py --mat <raw .mat file> --out . --assumed-dt 0.5 --skip-csv   # MAT -> data/cleanB*.npy
python src/phase2_alignment.py --project . --data-dir data --assumed-dt 0.5         # cycle detection -> segmentation/
python src/apply_timing_correction.py --project . --segmentation-dir segmentation   # 1.0 s / 0.5 s logging clock -> segmentation/corrected/
python src/phase4_features.py --project . --data-dir data --corrected-dir segmentation/corrected   # -> features/cycle_features_B*_{native,common_1s}.parquet
```

| File | What it does |
|---|---|
| `src/io_mat.py` | reads the raw MAT file, one voltage vector per cell |
| `src/segmentation.py`, `src/phase2_alignment.py` | finds every charge/discharge cycle and the rests at the characterizations |
| `src/timebase_correction.py`, `src/apply_timing_correction.py` | applies the logging clock (1.0 s in one epoch, 0.5 s elsewhere; 100 A) |
| `src/features.py` | per-cycle features: capacitance from the ramp slopes, reversal resistance, curvature, 0.1 V band capacitances, ... (also used by step 8 of the main pipeline, as `lib/cycle_features.py`) |
| `src/phase4_features.py` | runs `features.py` on every cycle and writes the per-cycle tables |
| `feature_policy.json`, `timing_policy.json`, `analysis_exclusions.json` | settings read by the scripts above |

The main pipeline uses only the native-grid tables and, from them, the 0.1 V band capacitances (step 3) and the
slope, reversal-resistance and curvature features (step 8).
