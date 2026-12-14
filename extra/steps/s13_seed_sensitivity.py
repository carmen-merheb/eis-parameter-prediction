"""Step 13 - how much the GP result depends on the random starts of its hyperparameter search (Section 6).

The sub-cycle model (S) for gamma1 at 2.2 V, lab fit (the flattest likelihood), leave-one-cell-out as in step 5, is
rerun for 10 different seed sets with:
  A. the first draft's kernel (one length scale per one-hot column), 2 restarts, one seed;
  B. the same kernel, 10 restarts, one seed;
  C. the kernel of lib/gp.py (one group correlation), 10 restarts, one seed;
  D. as C, predictions averaged over 5 seeds (the setting of every step).
The spread of the error over the 10 runs is what the seed alone can move a result.

In : results/s02_eis_parameters.csv, results/s03_inputs_subcycle.csv
Out: results/s13_seed_sensitivity.csv
"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib')); sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import warnings
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, RBF, WhiteKernel
from sklearn.preprocessing import StandardScaler
from config import RESULTS, N_JOBS
from gp import gp_predict, one_hot
from s05_benchmark import design, tables

V, FIT, P = 2.2, 'lab', 'gamma1'
warnings.filterwarnings('ignore')


def old_gp(Xtr, ytr, Xte, restarts, seed):
    sc = StandardScaler().fit(Xtr)
    k = ConstantKernel(1.0) * RBF(np.ones(Xtr.shape[1])) + WhiteKernel(1e-2)
    m = GaussianProcessRegressor(k, normalize_y=True, n_restarts_optimizer=restarts, random_state=seed)
    return m.fit(sc.transform(Xtr), ytr).predict(sc.transform(Xte))


def run(setting, rep):
    T, I = tables(); D, y1, tf = design(V, FIT, P, T, I)
    Xa = np.c_[one_hot(D.group), D.x]; y = D.y.values; pred = np.zeros(len(D))
    for c in sorted(D.cell.unique()):
        tr, te = (D.cell != c).values, (D.cell == c).values
        if setting == 'A: old kernel, 2 restarts':
            pred[te] = old_gp(Xa[tr], y[tr], Xa[te], 2, rep)
        elif setting == 'B: old kernel, 10 restarts':
            pred[te] = old_gp(Xa[tr], y[tr], Xa[te], 10, rep)
        elif setting == 'C: group kernel, 10 restarts':
            pred[te] = gp_predict(Xa[tr], y[tr], Xa[te], seeds=(rep,))
        else:
            pred[te] = gp_predict(Xa[tr], y[tr], Xa[te], seeds=tuple(range(5 * rep, 5 * rep + 5)))
    return dict(setting=setting, run=rep, error_pct=100 * np.abs(pred - y).sum() / np.abs(y).sum())


if __name__ == '__main__':
    settings = ['A: old kernel, 2 restarts', 'B: old kernel, 10 restarts', 'C: group kernel, 10 restarts',
                'D: group kernel, 10 restarts, 5 seeds averaged']
    R = pd.DataFrame(Parallel(n_jobs=N_JOBS)(delayed(run)(s, r) for s in settings for r in range(10)))
    R.to_csv(RESULTS / 's13_seed_sensitivity.csv', index=False)
    S = R.groupby('setting').error_pct.agg(['min', 'max', 'mean']); S['range'] = S['max'] - S['min']
    print(S.round(3).to_string())
