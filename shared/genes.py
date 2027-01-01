"""Gene-level gains under the optimal shared assignment.

Run from Analysis after atlas/rna.py: python -B shared/genes.py

The shared assignment minimizes the total number of gene-endpoint gains. Its total is a
sharp lower bound. Here the same assignment is read gene by gene and compared with the
linked reference and with the separate single-gene minima. Optimal assignments need not
be unique, so the calculation is repeated after random reordering of the anonymous
families, which lets the solver reach other optima of equal cost.

genes.csv         linked count, single-gene minimum and count under the shared assignment
gene_summary.csv  rank and linear agreement with the linked counts, for the released order
                  (order 0) and 20 reordered copies
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata

from analysis import Atlas, cost_matrix, gather, PRIMARY

HERE = Path(__file__).resolve().parent
ORDERS = 20


def spearman(u, v):
    return float(np.corrcoef(rankdata(u), rankdata(v))[0, 1])


def main():
    a = Atlas()
    X, Y = a.calls(PRIMARY)
    keep = X.any(axis=1) & Y.any(axis=1)
    X, Y = X[keep], Y[keep]
    t = gather(Y, a.link[a.read], len(a.x))
    linked = ((~X)*t).sum(1)
    top = np.sort(t, axis=1)[:, ::-1]
    minimum = np.where(np.arange(t.shape[1])[None, :] >= X.sum(1)[:, None], top, 0).sum(1)
    C = cost_matrix(X, t)
    rng = np.random.default_rng(7220)
    rows = []
    for order in range(ORDERS+1):
        cols = np.arange(len(C)) if order == 0 else rng.permutation(len(C))
        founder, family = linear_sum_assignment(C[:, cols])
        assert int(C[:, cols][founder, family].sum()) == 104464
        # Founder assigned to each family, then gains per gene under this history.
        shared = ((~X[:, founder])*t[:, cols[family]]).sum(1)
        assert shared.sum() == 104464 and (shared >= minimum).all()
        rows.append(dict(order=order, genes=len(X), total=int(shared.sum()), linked=int(linked.sum()),
                         spearman_shared=spearman(shared, linked), pearson_shared=float(np.corrcoef(shared, linked)[0, 1]),
                         error_shared=float(np.abs(shared-linked).mean()),
                         spearman_minimum=spearman(minimum, linked), pearson_minimum=float(np.corrcoef(minimum, linked)[0, 1]),
                         error_minimum=float(np.abs(minimum-linked).mean())))
        if order == 0:
            pd.DataFrame(dict(gene=a.gene[keep], linked=linked, minimum=minimum, shared=shared)).to_csv(HERE/'genes.csv', index=False)
    s = pd.DataFrame(rows)
    s.to_csv(HERE/'gene_summary.csv', index=False, float_format='%.10g')
    print(s.round(4).to_string(index=False))
    assert linked.sum() == 114688 and minimum.sum() == 44961
    assert s[['spearman_shared', 'spearman_minimum']].abs().le(1).all().all()


if __name__ == '__main__':
    main()
