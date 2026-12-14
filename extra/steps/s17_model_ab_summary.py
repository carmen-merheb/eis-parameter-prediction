"""Step 17 - Model A (sub-cycle) and Model B (sub-cycle + first EIS) from the raw-voltage sub-cycle: errors with 95 %
bootstrap intervals over cells, paired differences against the baselines and against the rebuilt sub-cycle, and the
per-parameter table.
In : results/s05_predictions.csv (raw sub-cycle), results/s05_predictions_rebuilt.csv (rebuilt sub-cycle)
Out: results/s17_bootstrap.csv, results/s17_paired.csv, results/s17_per_parameter.csv"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'lib'))
import numpy as np, pandas as pd
from config import PARAMS, RESULTS

MODELS = ['persist', 'sibling', 'sibling+first', 'N', 'N+first', 'S', 'S+first']


def nm(q, m):
    return 100 * np.abs(q[m] - q.true).sum() / np.abs(q.true).sum()


def mop(q, m):
    return np.mean([nm(g, m) for _, g in q.groupby('p')])


if __name__ == '__main__':
    P = pd.read_csv(RESULTS / 's05_predictions.csv')
    M = list(MODELS)
    PAIRS = [('S', 'persist'), ('S', 'sibling'), ('S', 'N'), ('S+first', 'sibling+first'), ('S+first', 'N+first')]
    # comparison with the rebuilt sub-cycle: needs a run of step 5 on s03_inputs_subcycle_rebuilt.csv, saved as
    # s05_predictions_rebuilt.csv (shipped in results/); skipped if that file is absent
    if (RESULTS / 's05_predictions_rebuilt.csv').exists():
        O = pd.read_csv(RESULTS / 's05_predictions_rebuilt.csv')[['V', 'fit', 'p', 'cell', 'carac', 'S', 'S+first']].rename(columns={'S': 'S_rebuilt', 'S+first': 'S+first_rebuilt'})
        P = P.merge(O, on=['V', 'fit', 'p', 'cell', 'carac'])
        M += ['S_rebuilt', 'S+first_rebuilt']; PAIRS += [('S', 'S_rebuilt'), ('S+first', 'S+first_rebuilt')]
    rng = np.random.default_rng(0); B, PR = [], []
    for (V, fit), q in P.groupby(['V', 'fit']):
        cells = np.array(sorted(q.cell.unique())); by = {c: q[q.cell == c] for c in cells}
        point = {m: mop(q, m) for m in M}; boots = []
        for _ in range(2000):
            qq = pd.concat([by[c] for c in rng.choice(cells, len(cells))]); boots.append({m: mop(qq, m) for m in M})
        boots = pd.DataFrame(boots); pc = {m: np.array([mop(by[c], m) for c in cells]) for m in M}
        for m in M:
            B.append(dict(V=V, fit=fit, model=m, error=point[m], lo=boots[m].quantile(.025), hi=boots[m].quantile(.975)))
        for a, b in PAIRS:
            d = boots[a] - boots[b]
            PR.append(dict(V=V, fit=fit, a=a, b=b, diff=point[a] - point[b], lo=d.quantile(.025), hi=d.quantile(.975), cells_a_better=int((pc[a] < pc[b]).sum())))
    B, PR = pd.DataFrame(B), pd.DataFrame(PR)
    B.to_csv(RESULTS / 's17_bootstrap.csv', index=False); PR.to_csv(RESULTS / 's17_paired.csv', index=False)
    PP = P.groupby(['fit', 'p']).apply(lambda q: pd.Series({m: nm(q, m) for m in M}), include_groups=False).reset_index()
    PP.to_csv(RESULTS / 's17_per_parameter.csv', index=False)
    pd.set_option('display.width', 250)
    print(B.assign(s=B.apply(lambda r: f'{r.error:.2f} [{r.lo:.2f}, {r.hi:.2f}]', axis=1)).pivot_table(index=['V', 'fit'], columns='model', values='s', aggfunc='first')[M].to_string())
    print(PR.round(2).to_string(index=False))
    print(PP.round(2).to_string(index=False))
