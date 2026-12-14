"""Piecewise retained-record clock implementing the user's timing rule."""
from __future__ import annotations
import numpy as np
import pandas as pd


class PiecewiseClock:
    """Scale intersample intervals inside [start, end), continuously.

    Epochs contain sample endpoints, not cycle ordinals. This clock preserves
    rests and offsets already in the retained record, without inventing time
    removed by earlier cleaning. Never use s*effective_dt to join epochs.
    """
    def __init__(self, epochs, base_dt=.5, multiplier=2.):
        self.epochs = np.asarray(epochs, dtype=np.int64).reshape(-1, 2)
        self.base_dt = float(base_dt)
        self.multiplier = float(multiplier)
        if self.base_dt <= 0 or self.multiplier < 1:
            raise ValueError('Invalid clock scale')
        if len(self.epochs):
            if (self.epochs[:, 0] >= self.epochs[:, 1]).any():
                raise ValueError('Epoch end must exceed start')
            if (self.epochs[1:, 0] < self.epochs[:-1, 1]).any():
                raise ValueError('Epochs must be ordered and nonoverlapping')

    def at(self, samples):
        # Fractional sample coordinates are used only for interpolation when
        # a physical-time feature horizon falls between recorded samples.
        index = np.asarray(samples, dtype=float)
        time = index*self.base_dt
        for start, end in self.epochs:
            time += np.clip(index-start, 0, end-start)*self.base_dt*(self.multiplier-1)
        return time

    def samples_at(self, times):
        """Invert the continuous clock, retaining fractional coordinates."""
        time = np.asarray(times, dtype=float)
        result = time/self.base_dt
        for start, end in self.epochs:
            first, last = float(self.at(start)), float(self.at(end))
            result = np.where(time >= last,
                              result-(end-start)*(self.multiplier-1), result)
            inside = (time >= first) & (time < last)
            result = np.where(inside, start+(time-first)/(self.base_dt*self.multiplier), result)
        return result

    def lookback_samples(self, samples, seconds=1.):
        """Sample coordinate exactly `seconds` earlier; NaN before record start.

        This gives two samples at 0.5 s and one at 1.0 s. Across a rate switch
        the coordinate may be fractional: interpolate voltage in physical
        time or flag it, rather than silently using an incorrect fixed lag.
        """
        if seconds <= 0: raise ValueError('Lookback must be positive')
        target = self.at(samples)-seconds
        return np.where(target >= 0, self.samples_at(target), np.nan)

    def dt_at(self, samples):
        index = np.asarray(samples, dtype=np.int64)
        result = np.full(index.shape, self.base_dt, dtype=float)
        for start, end in self.epochs:
            result[(index >= start) & (index < end)] *= self.multiplier
        return result

    def overlaps(self, a, b):
        a, b = np.asarray(a), np.asarray(b)
        result = np.zeros(a.shape, dtype=bool)
        for start, end in self.epochs: result |= (a < end) & (b > start)
        return result


def infer_epochs(table, expected_half_s, settings):
    """Infer one or more sustained recording epochs from cycle durations.

    The user's multiplier is fixed before examining targets. A rolling median
    finds the sustained time regime; individual short cycles are not scaled
    according to their quality flag or inferred capacitance.
    """
    window = int(settings['centered_rolling_median_cycles'])
    half = (table.dur_charge.to_numpy()+table.dur_discharge.to_numpy())/2
    median = pd.Series(half).rolling(window, center=True, min_periods=window//2+1).median()
    short = (median < expected_half_s*settings['short_regime_max_fraction_of_nominal_half_time']).to_numpy()
    edges = np.diff(np.r_[False, short, False].astype(np.int8))
    first, end = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    rows = []
    threshold = expected_half_s*settings['short_regime_max_fraction_of_nominal_half_time']
    for a, b in zip(first, end):
        if b-a < settings['minimum_contiguous_epoch_cycles']: continue
        first_row, last_row = table.iloc[a], table.iloc[b-1]
        # A switch can occur at the reversal inside the first/last cycle.
        # Do not double a normal neighboring half-cycle merely because the
        # cycle-average lies below the between-regime threshold.
        start_sample = int(first_row.sample_start if first_row.dur_charge < threshold
                           else first_row.sample_reversal)
        end_sample = int(last_row.sample_end if last_row.dur_discharge < threshold
                         else last_row.sample_reversal)
        rows.append({'cycle_first': int(table.cycle_idx.iloc[a]),
                     'cycle_last': int(table.cycle_idx.iloc[b-1]),
                     'sample_start': start_sample,
                     'sample_end': end_sample,
                     'n_cycles': int(b-a),
                     'raw_median_half_s': float(np.median(half[a:b]))})
    return rows


def correct_cycle_table(table, clock, expected_half_s):
    t = table.copy()
    t['t_start_corrected_s'] = clock.at(t.sample_start)
    t['t_reversal_corrected_s'] = clock.at(t.sample_reversal)
    t['t_end_corrected_s'] = clock.at(t.sample_end)
    t['dur_charge_corrected_s'] = t.t_reversal_corrected_s-t.t_start_corrected_s
    t['dur_discharge_corrected_s'] = t.t_end_corrected_s-t.t_reversal_corrected_s
    t['time_correction_applied'] = clock.overlaps(t.sample_start, t.sample_end)
    flags = t['flags'].fillna('').str.replace(
        r'(^|;)(short_half_cycle|long_half_cycle_or_pause)(?=;|$)', r'\1', regex=True)
    flags = flags.str.replace(r';+', ';', regex=True).str.strip(';').to_numpy(dtype=object)
    def add(mask, label):
        flags[mask] = np.where(flags[mask] == '', label, flags[mask]+';'+label)
    add((t.dur_charge_corrected_s < .5*expected_half_s) | (t.dur_discharge_corrected_s < .5*expected_half_s), 'short_half_cycle')
    add((t.dur_charge_corrected_s > 2*expected_half_s) | (t.dur_discharge_corrected_s > 2*expected_half_s), 'long_half_cycle_or_pause')
    # Boundary cycles are conservative exclusions from features because exact
    # within-cycle logger-switch timestamps were not supplied.
    boundary = np.zeros(len(t), dtype=bool)
    for start, end in clock.epochs:
        boundary |= ((t.sample_start <= start) & (t.sample_end >= start)) | (
            (t.sample_start <= end) & (t.sample_end >= end))
    add(boundary, 'timebase_transition')
    t['flags_corrected'] = flags
    t['valid_for_features_corrected'] = flags == ''
    t['cycle_idx_valid_corrected'] = np.cumsum(flags == '')
    return t
