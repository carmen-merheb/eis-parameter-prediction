"""Voltage-only cycle detection for the Checkpoint 2 review.

Samples are preserved. Extrema, flat-voltage rests and large steps are
diagnostics, not observed current or validated characterization timestamps.
The assumed sampling interval never becomes an observed clock.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.ndimage import median_filter, maximum_filter1d, minimum_filter1d
from scipy.signal import find_peaks


def runs(mask):
    edges = np.diff(np.r_[False, mask, False].astype(np.int8))
    return np.column_stack((np.flatnonzero(edges == 1),
                            np.flatnonzero(edges == -1)))


def alternate_extrema(indices, kinds, voltage):
    """Keep the most extreme candidate in each same-polarity run.

    A tie retains the first sample. This affects detector candidates only;
    it does not delete samples. The number removed is returned for the log.
    """
    if not len(indices):
        return indices, kinds, 0
    order = np.argsort(indices, kind="stable")
    indices, kinds = indices[order], kinds[order]
    start = np.r_[0, np.flatnonzero(np.diff(kinds)) + 1]
    length = np.diff(np.r_[start, len(indices)])
    score = kinds * np.asarray(voltage[indices])
    best = np.repeat(np.maximum.reduceat(score, start), length)
    eligible = np.flatnonzero(score == best)
    group = np.repeat(np.arange(len(start)), length)[eligible]
    selected = eligible[np.r_[True, np.diff(group) != 0]]
    return indices[selected], kinds[selected], int(len(indices) - len(selected))


def cycle_table(indices, kinds, voltage, dt, expected_half_s, rest_intervals,
                large_steps, minimum_swing=.35):
    columns = ["cycle_idx", "cycle_idx_valid", "t_start", "t_end",
               "sample_start", "sample_reversal", "sample_end", "Vmin", "Vmax",
               "dur_charge", "dur_discharge", "flags", "valid_for_features"]
    if len(indices) < 3:
        return pd.DataFrame(columns=columns)
    # A full cycle is min -> max -> min. Leading/trailing partial cycles
    # are not assigned invented endpoints.
    positions = np.flatnonzero((kinds[:-2] == -1) & (kinds[1:-1] == 1)
                              & (kinds[2:] == -1))
    a, b, c = indices[positions], indices[positions+1], indices[positions+2]
    low = np.minimum(voltage[a], voltage[c])
    high = voltage[b]
    charge, discharge = (b-a)*dt, (c-b)*dt
    flags = np.full(len(a), "", dtype=object)

    def add(mask, label):
        flags[mask] = np.where(flags[mask] == "", label, flags[mask]+";"+label)

    add((high-low) < minimum_swing, "small_swing")
    add((charge < .5*expected_half_s) | (discharge < .5*expected_half_s),
        "short_half_cycle")
    add((charge > 2*expected_half_s) | (discharge > 2*expected_half_s),
        "long_half_cycle_or_pause")
    bad_prefix = np.r_[0, np.cumsum(~np.isfinite(voltage), dtype=np.int64)]
    add((bad_prefix[c+1]-bad_prefix[a]) > 0, "nonfinite_samples")
    del bad_prefix
    if len(rest_intervals):
        left, right = rest_intervals[:, 0], rest_intervals[:, 1]
        j = np.searchsorted(right, a, side="right")
        overlap = (j < len(left))
        overlap[overlap] &= left[j[overlap]] < c[overlap]
        add(overlap, "rest_overlap")
    if len(large_steps):
        add(np.searchsorted(large_steps, c, side="right") >
            np.searchsorted(large_steps, a, side="right"), "large_step_candidate")
    good = flags == ""
    return pd.DataFrame({
        "cycle_idx": np.arange(1, len(a)+1),
        "cycle_idx_valid": np.cumsum(good),
        "t_start": a*dt, "t_end": c*dt,
        "sample_start": a, "sample_reversal": b, "sample_end": c,
        "Vmin": low, "Vmax": high, "dur_charge": charge,
        "dur_discharge": discharge, "flags": flags,
        "valid_for_features": good,
    }, columns=columns)


def detect(voltage, dt=.5, prominence=.15, expected_half_s=9.72,
           rest_min_s=30., rest_span_V=.015, jump_V=.35, chunk=1_000_000):
    """Chunked median-3 extrema detection, with count sensitivity checks.

    Flat intervals have <= rest_span_V range over a complete rest_min_s
    window. Large steps are candidates, including potentially legitimate
    reversal jumps. They are not automatically classified as splices.
    """
    n = len(voltage)
    rest_window = max(3, int(np.ceil(rest_min_s/dt))+1)
    rest_window += 1-rest_window % 2
    wlen = max(5, int(np.ceil(5*expected_half_s/dt)))
    wlen += 1-wlen % 2
    overlap = max(wlen+3, rest_window+3)
    distance = max(2, int(.35*expected_half_s/dt))
    extrema, kinds, prominences, flat_runs, steps = [], [], [], [], []
    for start in range(0, n, chunk):
        end = min(n, start+chunk)
        lo, hi = max(0, start-overlap), min(n, end+overlap)
        original = np.asarray(voltage[lo:hi], dtype=float)
        finite = np.isfinite(original)
        # Replacement is used only by detection, and all affected cycles
        # remain flagged from the unmodified input voltage below.
        work = original.copy()
        work[~finite] = 0.
        smooth = median_filter(work, size=3, mode="nearest")
        for kind in (1, -1):
            ix, properties = find_peaks(kind*smooth, distance=distance,
                                      prominence=prominence/2, wlen=wlen)
            absolute = ix+lo
            keep = (absolute >= start) & (absolute < end) & finite[ix]
            extrema.append(absolute[keep])
            kinds.append(np.full(int(keep.sum()), kind, dtype=np.int8))
            prominences.append(properties["prominences"][keep])
        span = maximum_filter1d(smooth, rest_window, mode="nearest") - minimum_filter1d(
            smooth, rest_window, mode="nearest")
        flat = (span <= rest_span_V) & (maximum_filter1d(
            (~finite).astype(np.uint8), rest_window, mode="nearest") == 0)
        centers = np.arange(start, end)
        block_flat = flat[start-lo:end-lo] & (centers >= rest_window//2) & (
            centers < n-rest_window//2)
        flat_runs.extend((runs(block_flat)+start).tolist())
        absolute_step = np.flatnonzero(np.abs(np.diff(original)) > jump_V)+lo+1
        steps.append(absolute_step[(absolute_step >= start) & (absolute_step < end)])
    ix = np.concatenate(extrema) if extrema else np.array([], dtype=np.int64)
    kind = np.concatenate(kinds) if kinds else np.array([], dtype=np.int8)
    prom = np.concatenate(prominences) if prominences else np.array([], dtype=float)
    # Merge adjacent flat-center intervals, then expand to the observed
    # voltage span responsible for each complete flat window.
    merged = []
    for a, b in flat_runs:
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(b, merged[-1][1])
        else:
            merged.append([a, b])
    expanded = []
    for a, b in merged:
        a, b = max(0, a-rest_window//2), min(n, b+rest_window//2)
        if expanded and a <= expanded[-1][1]:
            expanded[-1][1] = max(b, expanded[-1][1])
        else:
            expanded.append([a, b])
    rests = np.asarray(expanded, dtype=np.int64).reshape(-1, 2)
    large = np.unique(np.concatenate(steps)) if steps else np.array([], dtype=np.int64)
    sensitivity = []
    main = None
    for p in (prominence/2, prominence, 1.5*prominence):
        selected = prom >= p
        peaks, polarity, removed = alternate_extrema(ix[selected], kind[selected], voltage)
        table = cycle_table(peaks, polarity, voltage, dt, expected_half_s, rests, large)
        sensitivity.append({"prominence_V": p, "n_full_cycles": len(table),
                            "n_flagged_cycles": int((~table.valid_for_features).sum()),
                            "same_polarity_candidates_collapsed": removed})
        if p == prominence:
            main = table
    marker_rows = []
    for a, b in rests:
        marker_rows.append({"sample_start": int(a), "sample_end": int(b),
                            "marker_type": "flat_voltage_rest_candidate"})
    for s in large:
        marker_rows.append({"sample_start": int(s-1), "sample_end": int(s),
                            "marker_type": "large_step_candidate"})
    if len(main) > 1:
        plateau = (np.abs(np.diff(main.Vmin)) > .15) | (np.abs(np.diff(main.Vmax)) > .15)
        for s in main.sample_start.to_numpy()[1:][plateau]:
            marker_rows.append({"sample_start": int(s), "sample_end": int(s),
                                "marker_type": "plateau_shift_candidate"})
    markers = pd.DataFrame(marker_rows, columns=["sample_start", "sample_end", "marker_type"])
    if len(markers):
        markers = markers.sort_values(["sample_start", "marker_type"]).reset_index(drop=True)
        markers["cycle_idx_before"] = np.searchsorted(
            main.sample_end.to_numpy(), markers.sample_start, side="right")
        markers["duration_assumed_s"] = (markers.sample_end-markers.sample_start)*dt
        markers["marker_id"] = np.arange(1, len(markers)+1)
    else:
        markers = markers.assign(cycle_idx_before=pd.Series(dtype=int),
                                 duration_assumed_s=pd.Series(dtype=float),
                                 marker_id=pd.Series(dtype=int))
    return main, markers, sensitivity
