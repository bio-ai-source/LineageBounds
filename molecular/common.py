"""Compare three reporter histories to RNA over exactly the same lineage positions.

Run after atlas/rna.py. The three genes are the set with the reported tissue
direction in all matched strata and somatic cell types. Require reference RNA
coverage and resolved protein calls in every series. Exclude endpoints outside
the common founder set or with conflicting founder identities. Keep founders
with no remaining descendants. Shared RNA labels retain their original calls.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'transcriptome'))
from transcriptome import Atlas

REPORTERS = ['ZTF-6_SYS464.csv', 'HLH-2_SYS1049.csv', 'EGL-18_SYS673.csv']


def shared_positions(a):
    cells = pd.concat([a.x, a.y[a.y.annotation.ne('')]], ignore_index=True)
    cols = ['side', 'cell', 'founder']
    v = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz')
    for file in REPORTERS:
        gene = file.split('_')[0]
        u = v[(v.file == file) & (v.adjusted >= 0)][cols+['adjusted']]
        cells = cells.merge(u.rename(columns={'adjusted':gene}), on=cols, validate='1:1')
    cells = cells[cells.founder.isin(cells.loc[cells.side == 'x','cell'])].copy()
    x, y = a.calls()
    for file in REPORTERS:
        gene = file.split('_')[0]
        i, = np.flatnonzero(np.char.upper(a.gene.astype(str)) == gene)
        d = dict(zip(a.x.cell, x[i]))
        d.update(dict(zip(a.y.cell.iloc[a.read], y[i])))
        cells[gene.lower()] = cells.cell.map(d).astype(int)
    return cells


def summary(cells):
    x = cells[cells.side == 'x'].set_index('cell')
    y = cells[cells.side == 'y'].set_index('cell')
    j = x.index.get_indexer(y.founder)
    assert np.all(j >= 0)
    rows = []
    for file in REPORTERS:
        gene = file.split('_')[0]
        for layer, field in [('protein', gene), ('RNA', gene.lower())]:
            f = x[field].to_numpy(bool)
            z = y[field].to_numpy(bool)
            counts = np.bincount(j[z], minlength=len(x))
            r, p = int(f.sum()), int(z.sum())
            g = sum(sorted(counts, reverse=True)[r:])
            t = counts[~f].sum()
            assert 0 <= g <= t <= p
            rows.append(dict(gene=gene, layer=layer, founders=len(x), endpoints=len(y),
                             founder_labels=x.annotation.nunique(), endpoint_labels=y.annotation.nunique(),
                             positive_founders=r, positive_endpoints=p, certified=g, recorded=t,
                             positive_from_positive=p-t))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    data = shared_positions(Atlas())
    table = summary(data)
    data.to_csv(HERE/'common_cells.csv', index=False)
    table.to_csv(HERE/'common.csv', index=False)
    print(table.to_string(index=False))
