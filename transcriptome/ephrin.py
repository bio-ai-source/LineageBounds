"""Transcripts of the ephrin VAB-2/EFN-1 and its Eph receptor VAB-1 at the reference endpoints.

Run from Analysis: python -B transcriptome/ephrin.py

results/ephrin.csv  founders, endpoints, occupied and gained families of both genes, and the
                    endpoints at which both, one or neither transcript is called (primary rule).
                    One RNA annotation can cover several symmetric endpoints, so the comparison
                    is repeated with each distinct annotation counted once (columns *_annotations).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from transcriptome import Atlas, gather

HERE = Path(__file__).resolve().parent
GENES = ('vab-2', 'vab-1')


def main():
    a = Atlas()
    X, Y = a.calls()
    link = a.link[a.read]
    row = {g: i for i, g in enumerate(a.gene)}
    out = []
    for g in GENES:
        i = row[g]
        t = gather(Y[i:i+1], link, len(a.x))[0]
        out.append(dict(gene=g, founders=X.shape[1], founders_positive=int(X[i].sum()), endpoints=Y.shape[1], endpoints_positive=int(Y[i].sum()),
                        occupied=int((t > 0).sum()), gained_families=int(((t > 0) & ~X[i]).sum()), gains=int(t[~X[i]].sum()),
                        minimum_families=max(0, int((t > 0).sum())-int(X[i].sum())),
                        minimum_gains=int(np.sort(t)[::-1][int(X[i].sum()):].sum())))
    u, v = Y[row['vab-2']], Y[row['vab-1']]
    table = [[int((u & v).sum()), int((u & ~v).sum())], [int((~u & v).sum()), int((~u & ~v).sum())]]
    odds, p = fisher_exact(table)
    d = pd.DataFrame(out)
    d['both'], d['ligand_only'], d['receptor_only'], d['neither'] = table[0][0], table[0][1], table[1][0], table[1][1]
    d['expected_both'] = u.sum()*v.sum()/len(u)
    d['odds_ratio'], d['p'] = odds, p
    # Each distinct annotation once: endpoints with the same annotation share their calls.
    note = a.y.annotation.to_numpy()[np.asarray(a.read)]
    first = pd.DataFrame(dict(note=note, u=u, v=v)).groupby('note')
    assert (first[['u', 'v']].nunique() == 1).all().all()
    g = first.first()
    once = [[int((g.u & g.v).sum()), int((g.u & ~g.v).sum())], [int((~g.u & g.v).sum()), int((~g.u & ~g.v).sum())]]
    d['annotations'] = len(g)
    d['both_annotations'], d['ligand_only_annotations'], d['receptor_only_annotations'], d['neither_annotations'] = once[0][0], once[0][1], once[1][0], once[1][1]
    d['expected_both_annotations'] = g.u.sum()*g.v.sum()/len(g)
    d['odds_ratio_annotations'], d['p_annotations'] = fisher_exact(once)
    d.to_csv(HERE/'results/ephrin.csv', index=False, float_format='%.6g')
    print(d.to_string(index=False))
    assert list(d.minimum_families) == [16, 31] and list(d.minimum_gains) == [16, 47]
    assert d.annotations.iloc[0] == 197 and d.both_annotations.iloc[0] == 15 and 0 <= d.p_annotations.iloc[0] <= 1


if __name__ == '__main__':
    main()
