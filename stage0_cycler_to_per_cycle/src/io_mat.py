"""Inventory and export MATLAB voltage vectors, preserving original samples.

No timestamp is synthesized as an observed time. --assumed-dt only determines
plot axes and assumed recording duration. Raw B1..B8 are never silently renamed
cleanB1..cleanB8. Use --cell-map to select raw variables explicitly if necessary.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.io import loadmat, whosmat

CHUNK = 1_000_000


def longest_equal_run(vector):
    """Longest finite equal-valued run in samples, including chunk boundaries."""
    maximum, trailing, previous = 0, 0, None
    for start in range(0, len(vector), CHUNK):
        block = np.asarray(vector[start:start + CHUNK])
        if len(block) == 0:
            continue
        valid = np.isfinite(block)
        breaks = np.flatnonzero((block[1:] != block[:-1]) | ~valid[1:] | ~valid[:-1]) + 1
        edges = np.r_[0, breaks, len(block)]
        lengths = np.diff(edges)
        if previous is not None and valid[0] and np.isfinite(previous) and block[0] == previous:
            lengths[0] += trailing
        # A one-sample nonfinite run is not a stuck finite voltage.
        finite_runs = valid[edges[:-1]]
        if finite_runs.any():
            maximum = max(maximum, int(lengths[finite_runs].max()))
        trailing = int(lengths[-1]) if valid[-1] else 0
        previous = block[-1]
    return maximum


def vector_summary(vector, assumed_dt):
    finite_count, nan_count, inf_count, repeats, pairs, max_jump = 0, 0, 0, 0, 0, 0.0
    vmin, vmax, previous = np.inf, -np.inf, None
    for start in range(0, len(vector), CHUNK):
        block = np.asarray(vector[start:start + CHUNK])
        finite = block[np.isfinite(block)]
        finite_count += len(finite)
        nan_count += int(np.isnan(block).sum())
        inf_count += int(np.isinf(block).sum())
        if len(finite):
            vmin, vmax = min(vmin, float(finite.min())), max(vmax, float(finite.max()))
        both = np.isfinite(block[1:]) & np.isfinite(block[:-1])
        diffs = np.diff(block)[both]
        pairs += len(diffs)
        repeats += int((diffs == 0).sum())
        if len(diffs):
            max_jump = max(max_jump, float(abs(diffs).max()))
        if previous is not None and np.isfinite(previous) and len(block) and np.isfinite(block[0]):
            pairs += 1
            repeats += int(block[0] == previous)
            max_jump = max(max_jump, float(abs(block[0] - previous)))
        if len(block):
            previous = block[-1]
    # Inspect a contiguous prefix for quantization; this is a diagnostic, not proof.
    prefix = np.asarray(vector[:min(1_000_000, len(vector))])
    unique = np.unique(prefix[np.isfinite(prefix)])
    positive_steps = np.diff(unique)
    positive_steps = positive_steps[positive_steps > 0]
    return {
        "n_samples": len(vector), "dtype": str(vector.dtype),
        "n_finite": finite_count, "n_nan": nan_count, "n_inf": inf_count,
        "Vmin": vmin if finite_count else None, "Vmax": vmax if finite_count else None,
        "equal_adjacent_finite_pairs": repeats, "finite_adjacent_pairs": pairs,
        "equal_adjacent_fraction": repeats / pairs if pairs else None,
        "longest_identical_finite_run_samples": longest_equal_run(vector),
        "max_adjacent_voltage_jump_V": max_jump,
        "prefix_unique_voltage_step_median_V": float(np.median(positive_steps)) if len(positive_steps) else None,
        "prefix_unique_voltage_step_p10_V": float(np.quantile(positive_steps, .1)) if len(positive_steps) else None,
        "assumed_dt_s": assumed_dt,
        "assumed_duration_days": max(0, len(vector) - 1) * assumed_dt / 86400,
        "sampling_status": "unverified_no_timestamp_selected",
    }


def _numeric_counts(array):
    if array.dtype.kind not in "biufc":
        return None, None
    return int(np.isnan(array).sum()), int(np.isinf(array).sum())


def inventory_mat(path: Path):
    # scipy detects legacy MAT files; v7.3 requires h5py. Enumerate every variable.
    try:
        variables = whosmat(path)
    except (NotImplementedError, ValueError, OSError) as original_error:
        if importlib.util.find_spec("h5py") is None:
            raise RuntimeError("MAT inventory failed. If this is MATLAB v7.3, install h5py from requirements-optional.txt; scipy error: " + str(original_error)) from original_error
        import h5py
        if not h5py.is_hdf5(path):
            raise original_error
        rows = []
        with h5py.File(path) as file:
            for name, item in file.items():
                if name.startswith("#"):
                    continue
                if isinstance(item, h5py.Dataset):
                    nan_count = inf_count = 0
                    countable = item.dtype.kind in "biufc"
                    if countable:
                        # HDF5 stores MATLAB column vectors as 1 x N. Avoid
                        # reading their full length just to count missing values.
                        is_row_vector = item.ndim == 2 and item.shape[0] == 1
                        extent = item.shape[1] if is_row_vector else item.shape[0] if item.ndim else 1
                        for start in range(0, extent, CHUNK):
                            block = item[0, start:start + CHUNK] if is_row_vector else item[start:start + CHUNK] if item.ndim else item[()]
                            nans, infs = _numeric_counts(np.asarray(block))
                            nan_count += nans
                            inf_count += infs
                    rows.append({"name": name, "shape_matlab": list(item.shape[::-1]),
                                 "shape_on_disk": list(item.shape), "dtype": str(item.dtype),
                                 "n_nan": nan_count if countable else None,
                                 "n_inf": inf_count if countable else None,
                                 "storage": "v7.3_HDF5_dataset"})
                else:
                    rows.append({"name": name, "shape_matlab": None, "dtype": "MATLAB_group",
                                 "n_nan": None, "n_inf": None, "storage": "v7.3_HDF5_group"})
        return rows, "v7.3"
    rows = []
    for name, shape, matlab_class in variables:
        array = loadmat(path, variable_names=[name])[name]
        nans, infs = _numeric_counts(array)
        rows.append({"name": name, "shape_matlab": list(shape), "dtype": str(array.dtype),
                     "matlab_class": matlab_class, "n_nan": nans, "n_inf": infs,
                     "storage": "legacy_MAT"})
        del array
    return rows, "legacy"


def export_voltage(path, name, storage, destination):
    if storage == "v7.3":
        import h5py
        with h5py.File(path) as file:
            dataset = file[name]
            if not isinstance(dataset, h5py.Dataset) or dataset.dtype.kind not in "biuf":
                raise ValueError(f"Selected voltage variable is not a real numeric dataset: {name}")
            shape = dataset.shape
            if len(shape) > 2 or sum(s > 1 for s in shape) > 1:
                raise ValueError(f"Selected voltage variable is not a vector: {name} {shape}")
            n = int(np.prod(shape))
            output = np.lib.format.open_memmap(destination, mode="w+", dtype=dataset.dtype, shape=(n,))
            for start in range(0, n, CHUNK):
                end = min(n, start + CHUNK)
                if dataset.ndim == 1:
                    output[start:end] = dataset[start:end]
                elif shape[0] == 1:
                    output[start:end] = dataset[0, start:end]
                else:
                    output[start:end] = dataset[start:end, 0]
            output.flush()
            del output
    else:
        array = loadmat(path, variable_names=[name])[name]
        if array.dtype.kind not in "biuf" or array.ndim > 2 or sum(s > 1 for s in array.shape) > 1:
            raise ValueError(f"Selected voltage variable is not a real numeric vector: {name} {array.shape}")
        np.save(destination, array.reshape(-1, order="F"), allow_pickle=False)
        del array
    return np.load(destination, mmap_mode="r")


def run_mat_audit(path, output, assumed_dt=.5, cell_map=None, export_csv=True):
    path, output = Path(path).resolve(), Path(output)
    if not path.is_file():
        raise FileNotFoundError(f"MAT file not found: {path}")
    data_dir, results_dir = output / "data", output / "results"
    data_dir.mkdir(parents=True, exist_ok=True)
    results_dir.mkdir(parents=True, exist_ok=True)
    inventory, storage = inventory_mat(path)
    (results_dir / "mat_variables.json").write_text(json.dumps(inventory, indent=2))
    names = {row["name"] for row in inventory}
    selected, missing = {}, []
    explicit = cell_map or {}
    for cell in range(1, 9):
        if str(cell) in explicit:
            name = explicit[str(cell)]
            if name not in names:
                raise ValueError(f"Explicitly selected missing variable: {name}")
        else:
            aliases = [name for name in (f"cleanB{cell}", f"CleanB{cell}") if name in names]
            if len(aliases) > 1:
                raise ValueError(f"Ambiguous clean voltage variables for B{cell}; specify --cell-map")
            name = aliases[0] if aliases else None
        if name:
            selected[cell] = name
        else:
            missing.append(cell)
    summaries, issues = [], []
    parquet_available = bool(importlib.util.find_spec("pyarrow"))
    if not parquet_available:
        issues.append("Parquet not written: pyarrow unavailable; lossless NPY and optional CSV are present.")
    for cell, name in selected.items():
        vector = export_voltage(path, name, storage, data_dir / f"cleanB{cell}.npy")
        row = vector_summary(vector, assumed_dt)
        row.update({"cell": cell, "source_variable": name,
                    "expected_group_from_brief": "F1" if cell <= 3 else "F2" if cell <= 6 else "F3",
                    "group_mapping_status": "inspect_voltage_plot_and_range_before_confirming",
                    "source_is_clean_by_name": name.startswith(("clean", "Clean")),
                    "source_shape_matlab": next(x["shape_matlab"] for x in inventory if x["name"] == name)})
        summaries.append(row)
        if export_csv:
            with (data_dir / f"cleanB{cell}.csv").open("w") as stream:
                stream.write("Voltage\n")
                for start in range(0, len(vector), CHUNK):
                    np.savetxt(stream, np.asarray(vector[start:start + CHUNK]), fmt="%.17g")
        if parquet_available:
            import pyarrow as pa
            import pyarrow.parquet as pq
            writer = None
            try:
                for start in range(0, len(vector), CHUNK):
                    table = pa.table({"Voltage": np.asarray(vector[start:start + CHUNK])})
                    if writer is None:
                        writer = pq.ParquetWriter(data_dir / f"cleanB{cell}.parquet", table.schema)
                    writer.write_table(table)
            finally:
                if writer is not None:
                    writer.close()
        fig, axes = plt.subplots(1, 2, figsize=(12, 3.5), layout="constrained")
        indices = np.unique(np.linspace(0, max(0, len(vector) - 1), min(10000, len(vector))).astype(int))
        axes[0].plot(indices * assumed_dt / 86400, vector[indices], linewidth=.6)
        axes[0].set(xlabel="Assumed recording time (days)", ylabel="Voltage (V)", title=f"B{cell}: {name}")
        minute = min(len(vector), int(60 / assumed_dt) + 1)
        axes[1].plot(np.arange(minute) * assumed_dt, vector[:minute], marker=".", linewidth=.8)
        axes[1].set(xlabel="Assumed time (s)", ylabel="Voltage (V)", title="First minute; dt unverified")
        fig.savefig(results_dir / f"voltage_B{cell}.png", dpi=170)
        plt.close(fig)
        print(f"Exported B{cell} from {name}: {len(vector):,} samples", flush=True)
        del vector
    pd.DataFrame(summaries).to_csv(results_dir / "voltage_audit.csv", index=False)
    status = {"phase0_voltage_audit": "incomplete" if missing else "samples_audited_sampling_unverified",
              "missing_clean_cells": missing, "selected_variables": selected,
              "sampling_status": "0.5_s_is_an_assumption_until_timestamp_or_DAQ_confirmation",
              "issues": issues, "python": platform.python_version(), "input": str(path)}
    (results_dir / "mat_audit_status.json").write_text(json.dumps(status, indent=2))
    print(json.dumps(status, indent=2))
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mat", required=True, type=Path)
    parser.add_argument("--out", type=Path, default=Path("."))
    parser.add_argument("--assumed-dt", type=float, default=.5)
    parser.add_argument("--cell-map", type=Path, help='JSON such as {"1":"B1","2":"B2"}; explicit raw selection')
    parser.add_argument("--skip-csv", action="store_true", help="Save NPY/Parquet without large CSV exports")
    args = parser.parse_args()
    if args.assumed_dt <= 0:
        parser.error("--assumed-dt must be positive")
    cell_map = json.loads(args.cell_map.read_text()) if args.cell_map else None
    run_mat_audit(args.mat, args.out, args.assumed_dt, cell_map, not args.skip_csv)


if __name__ == "__main__":
    main()
