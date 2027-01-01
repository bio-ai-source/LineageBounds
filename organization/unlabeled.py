"""Test for concentration without the branch label of each family.

python -B organization/unlabeled.py [--write]
Families are then matched by size and number of resolved endpoints only, so that differences
among the major lineage branches also count as concentration. unlabeled.csv gives the smallest
e-value over all placements of the negative founders with and without branch labels (weight 2).
"""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from lineagebounds import concentration
from organize import inputs


def main():
    known = pd.read_csv(HERE/'concentration.csv').query('weight == 2 and information == "anonymous"').set_index(['panel', 'file'])
    rows = []
    for panel, f, d, _ in inputs():
        families = [(int(s), int(p), int(q)) for s, p, q in zip(d['size'], d.positive, d.negative)]
        with_labels, _ = concentration(len(d), int((d.call != 0).sum()), families, list(d.branch))
        without, _ = concentration(len(d), int((d.call != 0).sum()), families)
        k = known.loc[(panel, f)]
        assert np.isclose(with_labels, k.evidence, rtol=1e-8)
        rows.append(dict(panel=panel, file=f, gene=k.gene, strain=k.strain, branch_labels=with_labels, no_labels=without))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    a = p.parse_args()
    d = main()
    if a.write:
        d.to_csv(HERE/'unlabeled.csv', index=False, float_format='%.10g')
    else:
        pd.testing.assert_frame_equal(pd.read_csv(HERE/'unlabeled.csv'), d, check_dtype=False, rtol=1e-8)
    print(d.groupby('panel')[['branch_labels', 'no_labels']].agg(lambda v: (v >= 3200).sum()))
    print('Profiles above the threshold with labels but not without:', ((d.branch_labels >= 3200) & (d.no_labels < 3200)).sum())
