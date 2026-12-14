"""The Gaussian-process regressor used by every model in the paper.

Inputs: the first three columns are the one-hot cycling window (F1/F2/F3), the others are continuous.
Kernel:  c * RBF_ARD(continuous columns) * RBF_iso(one-hot columns) + white noise.
  On one-hot vectors the isotropic RBF equals 1 within a group and rho = exp(-1/l^2) between groups, so the group
  enters through ONE correlation hyperparameter instead of three length scales (fewer near-equal optima).
Continuous inputs and the target are standardized (normalize_y); positive parameters are modelled as log values by the
callers. Hyperparameters by maximum marginal likelihood from 11 starting points (1 + 10 restarts); predictions are
averaged over several seeds (config.GP_SEEDS), and the predictive variance combines the seeds' variances and the
spread of their means.
"""
import warnings
import numpy as np
from sklearn.base import clone
from sklearn.exceptions import ConvergenceWarning
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, RBF, WhiteKernel, Kernel, Hyperparameter
from sklearn.preprocessing import StandardScaler
from config import GP_SEEDS

N_GROUP = 3
LOG = {'convergence_warnings': 0, 'fits': 0}


class Columns(Kernel):
    """Applies `kernel` to the columns `cols` of the inputs only (hyperparameters passed through)."""

    def __init__(self, kernel, cols):
        self.kernel = kernel
        self.cols = cols

    def get_params(self, deep=True):
        p = dict(kernel=self.kernel, cols=self.cols)
        if deep:
            p.update(('kernel__' + k, v) for k, v in self.kernel.get_params().items())
        return p

    @property
    def hyperparameters(self):
        return [Hyperparameter('kernel__' + h.name, h.value_type, h.bounds, h.n_elements) for h in self.kernel.hyperparameters]

    @property
    def theta(self):
        return self.kernel.theta

    @theta.setter
    def theta(self, theta):
        self.kernel.theta = theta

    @property
    def bounds(self):
        return self.kernel.bounds

    def __call__(self, X, Y=None, eval_gradient=False):
        c = list(self.cols)
        return self.kernel(X[:, c], None if Y is None else Y[:, c], eval_gradient=eval_gradient)

    def diag(self, X):
        return self.kernel.diag(X[:, list(self.cols)])

    def is_stationary(self):
        return self.kernel.is_stationary()

    def __eq__(self, b):
        return type(self) is type(b) and self.kernel == b.kernel and list(self.cols) == list(b.cols)

    def __repr__(self):
        return f'{self.kernel}[cols {list(self.cols)}]'


def kernel(n_cols):
    cont = list(range(N_GROUP, n_cols)); grp = list(range(N_GROUP))
    return (ConstantKernel(1.0) * Columns(RBF(np.ones(len(cont))), cont) * Columns(RBF(1.0, (1e-2, 1e3)), grp)
            + WhiteKernel(1e-2))


def gp_predict(Xtr, ytr, Xte, restarts=10, seeds=None, return_std=False):
    """Mean (and std) prediction, averaged over seeds."""
    seeds = GP_SEEDS if seeds is None else seeds
    Xtr, Xte = np.asarray(Xtr, float), np.asarray(Xte, float)
    sc = StandardScaler().fit(Xtr[:, N_GROUP:])
    tr = np.c_[Xtr[:, :N_GROUP], sc.transform(Xtr[:, N_GROUP:])]; te = np.c_[Xte[:, :N_GROUP], sc.transform(Xte[:, N_GROUP:])]
    mus, sds = [], []
    for s in seeds:
        m = GaussianProcessRegressor(kernel(Xtr.shape[1]), normalize_y=True, n_restarts_optimizer=restarts, random_state=s)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always', ConvergenceWarning)
            m.fit(tr, ytr)
        LOG['fits'] += 1; LOG['convergence_warnings'] += sum(issubclass(x.category, ConvergenceWarning) for x in w)
        mu, sd = m.predict(te, return_std=True); mus.append(mu); sds.append(sd)
    mus, sds = np.array(mus), np.array(sds)
    mean = mus.mean(0)
    if return_std:
        return mean, np.sqrt((sds ** 2).mean(0) + mus.var(0))
    return mean


def one_hot(groups, windows=('F1', 'F2', 'F3')):
    return np.array([[g == w for w in windows] for g in groups], float)
