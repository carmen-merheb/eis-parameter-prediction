"""Run local Phase 2 and produce evidence for the Checkpoint 2 review.

No EIS fitting, bootstrap, features or machine-learning training is called.
Conflicting schedules and marker identities stay provisional for review.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from segmentation import detect


def fingerprint(path):
    stat = path.stat()
    return {"path": str(path.resolve()), "size": stat.st_size,
            "mtime_ns": stat.st_mtime_ns}


def candidates_for_cell(cell, cycles, markers, schedule, tolerance):
    rows = []
    for _, s in schedule[schedule.cell == cell].iterrows():
        for source in ("xlsx", "matlab"):
            target = s["cycles_"+source]
            row = {"cell": cell, "carac": int(s.carac), "schedule_source": source,
                   "cycles_source": target, "sample_index": np.nan,
                   "cycle_idx_detected": np.nan, "marker_id": np.nan,
                   "marker_type": "none", "marker_distance_cycles": np.nan,
                   "n_markers_within_tolerance": 0,
                   "window_side_primary": "after" if s.carac in (1, 9) else "before",
                   "status": "missing_schedule", "requires_confirmation": True}
            if not np.isfinite(target):
                rows.append(row)
                continue
            target = int(target)
            if target == 0 and len(cycles):
                row.update(sample_index=int(cycles.sample_start.iloc[0]),
                           cycle_idx_detected=0, marker_type="first_complete_cycle",
                           status="start_window_candidate")
            elif target > len(cycles) or not len(cycles):
                row["status"] = "beyond_detected_coverage"
            else:
                limit = max(tolerance, round(.01*target))
                nearby = markers[np.abs(markers.cycle_idx_before-target) <= limit].copy()
                row["n_markers_within_tolerance"] = len(nearby)
                if len(nearby):
                    nearby["distance"] = np.abs(nearby.cycle_idx_before-target)
                    m = nearby.sort_values(["distance", "sample_start"]).iloc[0]
                    # C9 needs the end of a candidate interruption, not a
                    # pre-rest window. The identity of that rest is unproven.
                    sample = m.sample_end if s.carac == 9 else m.sample_start
                    row.update(sample_index=int(sample), marker_id=int(m.marker_id),
                               cycle_idx_detected=int(m.cycle_idx_before),
                               marker_type=m.marker_type,
                               marker_distance_cycles=int(m.distance),
                               status="marker_candidate_needs_identity_review")
                else:
                    row.update(sample_index=int(cycles.sample_end.iloc[target-1]),
                               cycle_idx_detected=target,
                               marker_type="cycle_count_fallback",
                               status="post_rest_unlocated" if s.carac == 9 else
                               "count_fallback_unverified")
            rows.append(row)
    return rows


def alignment_review(candidates, schedule):
    rows = []
    for _, s in schedule.iterrows():
        selected = candidates[(candidates.cell == s.cell) & (candidates.carac == s.carac)]
        common = pd.notna(s.cycles_xlsx) and pd.notna(s.cycles_matlab) and (
            s.cycles_xlsx == s.cycles_matlab)
        c = selected[selected.schedule_source == "xlsx"].iloc[0]
        rows.append({"cell": int(s.cell), "carac": int(s.carac),
                     "sample_index": c.sample_index if common else np.nan,
                     "cycle_idx_detected": c.cycle_idx_detected if common else np.nan,
                     "cycles_xlsx": s.cycles_xlsx, "cycles_matlab": s.cycles_matlab,
                     "marker_type": c.marker_type if common else "schedule_conflict",
                     "confidence": "provisional" if common else "unresolved",
                     "notes": c.status if common else "compare both candidate rows; no source selected",
                     "requires_confirmation": True})
    return pd.DataFrame(rows)


def window_candidates(candidates, cycle_tables, sizes):
    rows = []
    for _, c in candidates.iterrows():
        table = cycle_tables[int(c.cell)]
        if not np.isfinite(c.cycle_idx_detected):
            continue
        boundary = int(c.cycle_idx_detected)
        for k in sizes:
            for side in ("before", "after"):
                lo, hi = (boundary-k, boundary) if side == "before" else (boundary, boundary+k)
                usable = lo >= 0 and hi <= len(table)
                part = table.iloc[max(0, lo):max(0, hi)] if usable else table.iloc[:0]
                flagged = int((~part.valid_for_features).sum())
                rows.append({"cell": int(c.cell), "carac": int(c.carac),
                             "schedule_source": c.schedule_source, "K": k, "side": side,
                             "is_primary": side == c.window_side_primary,
                             "cycle_first": lo+1 if usable else np.nan,
                             "cycle_last": hi if usable else np.nan,
                             "sample_start": part.sample_start.iloc[0] if len(part) else np.nan,
                             "sample_end": part.sample_end.iloc[-1] if len(part) else np.nan,
                             "n_flagged_cycles": flagged,
                             "complete_window_detected": usable,
                             "post_rest_identity_verified": False if c.carac == 9 else np.nan,
                             "requires_confirmation": True})
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path("."))
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--cells", type=int, nargs="+", default=list(range(1, 9)))
    parser.add_argument("--assumed-dt", type=float, default=.5)
    parser.add_argument("--prominence", type=float, default=.15)
    parser.add_argument("--rest-min-seconds", type=float, default=30.)
    parser.add_argument("--rest-span-volts", type=float, default=.015)
    parser.add_argument("--jump-volts", type=float, default=.35)
    parser.add_argument("--marker-tolerance-cycles", type=int, default=100)
    parser.add_argument("--window-cycles", type=int, nargs="+", default=[100, 500, 2000])
    parser.add_argument("--max-samples", type=int, help="Test a prefix only; never claim full coverage")
    args = parser.parse_args()
    if args.assumed_dt <= 0 or args.prominence <= 0 or args.rest_min_seconds <= 0:
        parser.error("sampling interval, prominence and rest duration must be positive")
    if any(c not in range(1, 9) for c in args.cells):
        parser.error("cells must be B1 through B8")
    project = args.project.resolve()
    data = args.data_dir.resolve()
    output = project/"segmentation"
    if args.max_samples:
        output = output/f"prefix_{args.max_samples}"
    output.mkdir(parents=True, exist_ok=True)
    plots = output/"figures"
    plots.mkdir(exist_ok=True)
    schedule = pd.read_csv(project/"results/cycle_schedule_comparison.csv")
    schedule = schedule[schedule.cell.isin(args.cells)]
    input_files = {cell: data/f"cleanB{cell}.npy" for cell in args.cells}
    missing = [str(p) for p in input_files.values() if not p.is_file()]
    if missing:
        parser.error("Missing exported NPY files: "+", ".join(missing)+
                     ". Run src/io_mat.py on the local MAT first; see README.md.")
    core_hash = hashlib.sha256(Path(__file__).with_name("segmentation.py").read_bytes()).hexdigest()
    settings = {k: v for k, v in vars(args).items() if k not in ("project", "data_dir")}
    settings["segmentation_code_sha256"] = core_hash
    settings["runner_code_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    summaries, all_markers, candidate_rows, cycle_tables = [], [], [], {}
    parquet_available = True
    for cell, path in input_files.items():
        print(f"B{cell}: inspecting local NPY (no EIS refitting)", flush=True)
        signature = {"input": fingerprint(path), "settings": settings}
        meta_path = output/f"B{cell}_cache.json"
        cycle_path = output/f"B{cell}_cycles.parquet"
        csv_path = output/f"B{cell}_cycles.csv.gz"
        marker_path = output/f"B{cell}_markers.csv"
        previous = json.loads(meta_path.read_text()) if meta_path.exists() else {}
        if previous.get("signature") == signature and marker_path.exists() and (
                cycle_path.exists() or csv_path.exists()):
            cycles = pd.read_parquet(cycle_path) if cycle_path.exists() else pd.read_csv(csv_path)
            markers = pd.read_csv(marker_path)
            summary = previous["summary"]
            print(f"B{cell}: reused {len(cycles):,} saved cycles", flush=True)
        else:
            voltage = np.load(path, mmap_mode="r", allow_pickle=False)
            if voltage.ndim != 1 or voltage.dtype.kind != "f":
                parser.error(f"{path} must be a one-dimensional float vector from io_mat.py")
            if args.max_samples:
                voltage = voltage[:args.max_samples]
            expected = 29.88 if cell in (7, 8) else 9.72
            cycles, markers, sensitivity = detect(
                voltage, dt=args.assumed_dt, prominence=args.prominence,
                expected_half_s=expected, rest_min_s=args.rest_min_seconds,
                rest_span_V=args.rest_span_volts, jump_V=args.jump_volts)
            try:
                cycles.to_parquet(cycle_path, index=False)
                csv_path.unlink(missing_ok=True)
            except ImportError:
                parquet_available = False
                cycles.to_csv(csv_path, index=False, compression="gzip")
                cycle_path.unlink(missing_ok=True)
            markers.to_csv(marker_path, index=False)
            counts = [s["n_full_cycles"] for s in sensitivity]
            summary = {"cell": cell, "n_samples_examined": len(voltage),
                       "n_full_cycles_detected": len(cycles),
                       "n_cycles_flagged": int((~cycles.valid_for_features).sum()),
                       "n_rest_candidates": int((markers.marker_type == "flat_voltage_rest_candidate").sum()),
                       "n_large_step_candidates": int((markers.marker_type == "large_step_candidate").sum()),
                       "first_complete_cycle_start_sample": int(cycles.sample_start.iloc[0]) if len(cycles) else None,
                       "median_charge_duration_assumed_s": float(cycles.dur_charge.median()) if len(cycles) else None,
                       "median_discharge_duration_assumed_s": float(cycles.dur_discharge.median()) if len(cycles) else None,
                       "detector_cycle_count_range": [min(counts), max(counts)],
                       "prominence_sensitivity": sensitivity,
                       "parquet_written": cycle_path.exists(),
                       "coverage_scope": "prefix_only" if args.max_samples else "complete_exported_vector",
                       "clock_status": "dt_assumed; cleaned sample order; calendar gaps unknown"}
            fig, axes = plt.subplots(3, 1, figsize=(11, 8), constrained_layout=True)
            step = max(1, len(voltage)//15000)
            # A sample-strided waveform aliases the fast cycling into a
            # misleading slow envelope. Preserve each display bin's extrema.
            n_bins = len(voltage)//step
            bins = voltage[:n_bins*step].reshape(n_bins, step)
            x = (np.arange(n_bins)+.5)*step
            axes[0].fill_between(x*args.assumed_dt/86400,
                                 np.nanmin(bins, axis=1), np.nanmax(bins, axis=1),
                                 color="tab:blue", alpha=.6, lw=0)
            axes[0].set(xlabel="Assumed retained-record time (days)", ylabel="Voltage (V)",
                        title=f"B{cell}: binned voltage range; sampling interval unverified; removed time unknown")
            for _, marker in markers.iterrows():
                axes[0].axvline(marker.sample_start*args.assumed_dt/86400, color="tab:red", alpha=.1, lw=.5)
            if len(cycles):
                axes[1].plot(cycles.cycle_idx, cycles.Vmin, lw=.4, label="Vmin")
                axes[1].plot(cycles.cycle_idx, cycles.Vmax, lw=.4, label="Vmax")
                axes[1].legend()
                axes[1].set(xlabel="Detected full cycle (includes flagged cycles)", ylabel="Voltage (V)")
                d = np.r_[cycles.dur_charge.to_numpy(), cycles.dur_discharge.to_numpy()]
                axes[2].hist(d[d <= np.quantile(d, .995)], bins=60)
                axes[2].axvline(expected, color="tab:red", label="Nominal Q / 100 A")
                axes[2].legend()
            axes[2].set(xlabel="Half-cycle duration (assumed s; histogram omits upper 0.5%)", ylabel="Count")
            fig.savefig(plots/f"segmentation_B{cell}.png", dpi=150)
            plt.close(fig)
            meta_path.write_text(json.dumps({"signature": signature, "summary": summary}, indent=2))
            print(f"B{cell}: {len(cycles):,} cycles; {summary['n_cycles_flagged']:,} flagged", flush=True)
        parquet_available &= bool(summary["parquet_written"])
        cycle_tables[cell] = cycles
        summaries.append(summary)
        all_markers.append(markers.assign(cell=cell))
        candidate_rows.extend(candidates_for_cell(cell, cycles, markers, schedule,
                                                 args.marker_tolerance_cycles))
    candidates = pd.DataFrame(candidate_rows)
    candidates.to_csv(output/"carac_alignment_candidates.csv", index=False)
    alignment_review(candidates, schedule).to_csv(output/"carac_alignment.csv", index=False)
    window_candidates(candidates, cycle_tables, args.window_cycles).to_csv(
        output/"window_candidates.csv", index=False)
    pd.concat(all_markers, ignore_index=True).to_csv(output/"interruptions.csv", index=False)
    flat_summary = [{k: v for k, v in s.items() if k not in
                     ("prominence_sensitivity", "detector_cycle_count_range")} for s in summaries]
    pd.DataFrame(flat_summary).to_csv(output/"segmentation_summary.csv", index=False)
    review = {"phase": "2 and provisional 3; stop for Checkpoint 2 review",
              "settings": settings, "cells": summaries,
              "all_cycles_parquet_available": parquet_available,
              "eis_fits_or_bootstrap_repeated": False,
              "alignment_finalized": False,
              "unresolved": ["Unverified sampling interval and unknown deleted calendar time",
                             "Marker identity: large steps can be ordinary current reversals",
                             "Both schedule candidates retained where cycle counts conflict",
                             "Carac 9 requires verified post-rest identity before feature windows",
                             "Count sensitivity is a detector check, not a confidence interval"],
              "review_files": ["segmentation_summary.csv", "interruptions.csv",
                               "carac_alignment.csv", "carac_alignment_candidates.csv",
                               "window_candidates.csv", "figures/segmentation_B1..8.png"]}
    (output/"alignment_review.json").write_text(json.dumps(review, indent=2))
    print(f"Saved review outputs to {output}. Stop for Checkpoint 2 alignment review.", flush=True)
    if not parquet_available:
        print("Parquet engine unavailable: cycles saved as CSV.gz. Install pyarrow for Parquet.", flush=True)


if __name__ == "__main__":
    main()
