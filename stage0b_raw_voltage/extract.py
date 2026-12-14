"""Stage 0b, step 1: the raw voltage samples around the start of the 2 s interval of every charge.

Run on the PC that holds the laboratory's cycling file (workspace14october2022V1.mat, 2.2 GB):
    python extract.py <path to workspace14october2022V1.mat> <output folder>
Writes raw_cycles_B1.npz ... raw_cycles_B8.npz (a few MB each), read by build_per_cycle.py.

The .mat file holds, for each cell n:
  cleanB<n>  the cell voltage, one value per logged sample (0.5 s or 1 s apart);
  Peaks<n>   one row per cycle: 0 charge length (samples), 1 Vmax, 2 discharge length (samples), 3 Vmin,
             4 sample index of Vmax, 5 sample index of Vmin, 6 quality flag (-1, 0, +1). Indices are MATLAB's
             (1-based) and are converted here. Row 0 has no previous trough and is never valid.
The charge of row i runs from the previous trough, Peaks[i-1, 5], to this row's peak, Peaks[i, 4].

For each row: j is the first sample of the charge at or above V0 (2.6 V F1, 3.4 V F2, 2.7 V F3), with the sample
before it below V0. Stored: the 7 samples j-1 ... j+5 (volts x 1e4, rounded), the charge length in samples,
the flag and the cycle's Vmin and Vmax. A row is valid when the crossing exists, all 7 samples are finite and the
end of the 2 s interval (j+4 at 0.5 s logging, j+2 at 1 s) is not after the peak, i.e. both readings lie in the
same charge. The logging interval of a cycle follows from its charge length: at least THR samples means 0.5 s.
THR is midway between the two logging rates (charges last 10-13.5 s in F1 and F2 and 30 s in F3).

This file replaces the script originally run on the PC, which was not kept with the package. Its output format
is the one build_per_cycle.py reads. To confirm it reproduces the original inputs, run build_per_cycle.py and
build_inputs.py and compare results/s03_inputs_subcycle.csv with the version in this package (check_stage0b.py).
"""
import re
import sys
from pathlib import Path
import numpy as np

V0 = {1: 2.6, 2: 2.6, 3: 2.6, 4: 3.4, 5: 3.4, 6: 3.4, 7: 2.7, 8: 2.7}
THR = {1: 15, 2: 15, 3: 15, 4: 15, 5: 15, 6: 15, 7: 45, 8: 45}


def load(src, names):
    """Read the named variables of the .mat file (v7 through scipy, v7.3 through h5py)."""
    try:
        from scipy.io import loadmat
        d = loadmat(src, variable_names=names)
        return [np.asarray(d[n], float) for n in names]
    except NotImplementedError:
        import h5py
        with h5py.File(src, 'r') as f:
            return [np.asarray(f[n][()], float).T for n in names]   # h5py gives MATLAB arrays transposed


def extract(V, P, v0, thr):
    V = np.asarray(V, float).ravel()
    n = len(P)
    ipk = P[:, 4].astype(np.int64) - 1                     # 0-based sample index of each peak
    itr = P[:, 5].astype(np.int64) - 1                     # 0-based sample index of each trough
    start = np.r_[-1, itr[:-1]]                            # previous trough = start of this charge
    above = V >= v0
    up = np.flatnonzero(above[1:] & ~above[:-1]) + 1       # samples where the voltage first reaches v0
    k = np.searchsorted(up, start + 1)                     # first upward crossing after the charge starts
    j = np.where(k < len(up), up[np.minimum(k, len(up) - 1)], -1)
    ncharge = (ipk - start).astype(np.int32)
    dt05 = ncharge >= thr
    last = np.where(dt05, j + 4, j + 2)                    # sample 2 s after the crossing
    idx = j[:, None] + np.arange(-1, 6)[None, :]
    inside = (idx >= 0) & (idx < len(V))
    win = np.where(inside, V[np.clip(idx, 0, len(V) - 1)], np.nan)
    valid = ((start >= 0) & (j > start) & (j - 1 >= start) & (last <= ipk) & np.isfinite(win).all(axis=1))
    win_i = np.where(np.isfinite(win), np.rint(win * 1e4), -1).astype(np.int32)
    return dict(win=win_i, ncharge=ncharge, valid=valid, flag=P[:, 6].astype(np.int8),
                vmin=np.rint(P[:, 3] * 1e4).astype(np.int32), vmax=np.rint(P[:, 1] * 1e4).astype(np.int32),
                V0=np.float64(v0), thr=np.int32(thr), n=np.int64(n))


if __name__ == '__main__':
    src, out = Path(sys.argv[1]), Path(sys.argv[2] if len(sys.argv) > 2 else '.')
    out.mkdir(parents=True, exist_ok=True)
    for c in range(1, 9):
        V, P = load(src, [f'cleanB{c}', f'Peaks{c}'])
        z = extract(V, P, V0[c], THR[c])
        np.savez_compressed(out / f'raw_cycles_B{c}.npz', **z)
        print(f'B{c}: {len(P):,} cycles, {z["valid"].mean():.2%} valid, '
              f'{(z["ncharge"] < THR[c]).mean():.1%} logged at 1 s  ->  {out / f"raw_cycles_B{c}.npz"}')
        del V, P, z
