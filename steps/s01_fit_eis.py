"""Step 1 - fit the six-parameter circuit to every 40 C spectrum of B1-B8 (C9 left out).

1. Each spectrum's own capacitive part (Im Z <= 0) is fitted with the lab fit and the joint fit. These fits are used
   only for the outlier rules (config.py): a spectrum is left out when the residual of BOTH fits is an outlier at its
   voltage (modified z-score of log residual > 3.5), or when Rs of both fits is more than 50 % away from the cell's
   own median Rs at that voltage (a contact change shifts the spectrum without spoiling the fit).
2. Common band: the capacitive part starts anywhere between about 20 and 210 Hz depending on the spectrum, which would
   change how much of the high-frequency arc each fit sees. Every spectrum is therefore refitted over one band per
   voltage: from the highest frequency that is capacitive in every kept spectrum at that voltage, down to 10 mHz.
   These common-band fits are the dataset used everywhere else (lab fit, tight-tolerance lab-fit variant, joint fit).

In : inputs/eis_40C/*/B<cell>_C<carac>_V<1|3|5>.txt
Out: results/s01_eis_fits_ownband.csv   own-band fits, residuals, z-scores, outlier flag
     results/s01_common_band.json        upper frequency of the common band per voltage
     results/s01_eis_fits.csv            common-band fits: *_lab, *_labtight, *_joint, residuals, points
     results/s01_band_effect.csv         how much each parameter moves between own band and common band
     results/s01_lab_vs_tight.csv        MATLAB-like lab fit vs tight-tolerance variant
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import json, re
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from config import EIS_FOLDERS, V_CODE, PARAMS, EXCLUDED_CARAC, RESULTS, N_JOBS, OUTLIER_Z, RS_JUMP
from eis import load, lab_fit, lab_fit_tight, joint_fit, joint_seed, rel_residual


def spectra():
    keys = set()
    for f in EIS_FOLDERS:
        for p in f.glob('B*_C*_V*.txt'):
            m = re.fullmatch(r'B(\d)_C(\d+)_V([135])\.txt', p.name)
            if m:
                c, k, v = map(int, m.groups())
                if k not in EXCLUDED_CARAC:
                    keys.add((c, k, V_CODE[v]))
    return sorted(keys)


def own_band(c, k, V):
    omega, Z, d = load(c, k, V)
    a = lab_fit(omega, Z); b, flags = joint_fit(omega, Z, a, joint_seed(c, k, V))
    return dict(cell=c, carac=k, V=V, f_start_Hz=omega[0] / (2 * np.pi), n_points=len(Z), n_total=len(d),
                **{f'{p}_lab': x for p, x in zip(PARAMS, a)}, **{f'{p}_joint': x for p, x in zip(PARAMS, b)},
                residual_lab_pct=rel_residual(omega, Z, a), residual_joint_pct=rel_residual(omega, Z, b), joint_flags=';'.join(flags))


def common(c, k, V, fmax):
    omega, Z, d = load(c, k, V, fmax)
    a = lab_fit(omega, Z); t = lab_fit_tight(omega, Z); b, flags = joint_fit(omega, Z, a, joint_seed(c, k, V))
    return dict(cell=c, carac=k, V=V, band_top_Hz=omega[0] / (2 * np.pi), n_points=len(Z), n_total=len(d),
                **{f'{p}_lab': x for p, x in zip(PARAMS, a)}, **{f'{p}_labtight': x for p, x in zip(PARAMS, t)},
                **{f'{p}_joint': x for p, x in zip(PARAMS, b)},
                residual_lab_pct=rel_residual(omega, Z, a), residual_joint_pct=rel_residual(omega, Z, b),
                joint_flags=';'.join(flags))


def robust_z(x):
    x = np.log(x); mad = np.median(np.abs(x - x.median()))
    return (x - x.median()) / (1.4826 * mad)


if __name__ == '__main__':
    keys = spectra()
    O = pd.DataFrame(Parallel(n_jobs=N_JOBS)(delayed(own_band)(*k) for k in keys)).sort_values(['cell', 'carac', 'V'])
    for f in ('lab', 'joint'):
        O[f'z_{f}'] = O.groupby('V')[f'residual_{f}_pct'].transform(robust_z)
    for f in ('lab', 'joint'):
        O[f'rs_dev_{f}'] = O[f'Rs_{f}'] / O.groupby(['cell', 'V'])[f'Rs_{f}'].transform('median') - 1
    O['outlier_residual'] = (O.z_lab > OUTLIER_Z) & (O.z_joint > OUTLIER_Z)
    O['outlier_rs_jump'] = (O.rs_dev_lab.abs() > RS_JUMP) & (O.rs_dev_joint.abs() > RS_JUMP)
    O['outlier'] = O.outlier_residual | O.outlier_rs_jump
    O.to_csv(RESULTS / 's01_eis_fits_ownband.csv', index=False)
    band = {float(V): float(q[~q.outlier].f_start_Hz.min()) for V, q in O.groupby('V')}
    (RESULTS / 's01_common_band.json').write_text(json.dumps(band, indent=1))
    print('outliers:', O[O.outlier][['cell', 'carac', 'V']].values.tolist())
    print('common band upper frequency (Hz):', {k: round(v, 1) for k, v in band.items()})

    C = pd.DataFrame(Parallel(n_jobs=N_JOBS)(delayed(common)(c, k, V, band[V]) for c, k, V in keys)).sort_values(['cell', 'carac', 'V'])
    C = C.merge(O[['cell', 'carac', 'V', 'f_start_Hz', 'outlier']], on=['cell', 'carac', 'V'])
    C.to_csv(RESULTS / 's01_eis_fits.csv', index=False)

    K = C[~C.outlier].merge(O[['cell', 'carac', 'V'] + [f'{p}_{f}' for p in PARAMS for f in ('lab', 'joint')]],
                            on=['cell', 'carac', 'V'], suffixes=('', '_own'))
    rows = []
    for V, q in K.groupby('V'):
        for f in ('lab', 'joint'):
            for p in PARAMS:
                d = 100 * (q[f'{p}_{f}'] / q[f'{p}_{f}_own'] - 1)
                rows.append(dict(V=V, fit=f, parameter=p, median_abs_change_pct=d.abs().median(), max_abs_change_pct=d.abs().max()))
    E = pd.DataFrame(rows); E.to_csv(RESULTS / 's01_band_effect.csv', index=False)
    rows = []
    for p in PARAMS:
        d = 100 * np.abs(C[f'{p}_labtight'] / C[f'{p}_lab'] - 1)
        rows.append(dict(parameter=p, median_abs_diff_pct=d.median(), max_abs_diff_pct=d.max()))
    pd.DataFrame(rows).to_csv(RESULTS / 's01_lab_vs_tight.csv', index=False)
    pd.set_option('display.width', 200)
    print(f'{len(C)} spectra fitted over the common band')
    print('median |change| own band -> common band (%):')
    print(E.pivot_table(index=['fit', 'V'], columns='parameter', values='median_abs_change_pct')[PARAMS].round(2).to_string())
    print(pd.read_csv(RESULTS / 's01_lab_vs_tight.csv').round(4).to_string(index=False))
