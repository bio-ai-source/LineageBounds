"""Matched intestinal RNA checks using the deposited GSE126954 count subsets.

Run from Analysis: python -B tissue_checks/somatic_rna.py
Use --write only to refresh CSV files. No downloads or simulation.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ATLAS = ROOT.parent / 'atlas'
I = ATLAS / 'inputs'
FOCUS = ['ZTF-6', 'HLH-2']


def read_counts():
    cells = pd.read_csv(I / 'tissue_cells.csv.gz')
    genes = pd.read_csv(I / 'RNA_genes.csv')
    z = pd.read_csv(I / 'tissue_counts.csv.gz')
    assert cells.index1.is_unique and genes.index1.is_unique
    assert not z.duplicated(['cell', 'gene']).any() and (z.umi > 0).all()
    rows = pd.Index(cells.index1).get_indexer(z.cell)
    cols = pd.Index(genes.index1).get_indexer(z.gene)
    assert min(rows) >= 0 and min(cols) >= 0
    X = np.zeros((len(cells), len(genes)), dtype=np.int32)
    X[rows, cols] = z.umi
    assert np.all(X.sum(axis=1) <= cells.matrix_umi)
    assert np.all(cells.matrix_umi > 0)
    return cells, X, genes.gene_short_name.str.upper().tolist()


def run():
    cells, X, symbols = read_counts()
    depth = cells.matrix_umi.to_numpy()
    focus = [symbols.index(name) for name in FOCUS]
    strata, summary, types, by_gene, typed_counts = [], [], [], [], []
    for other, width in [('all', 60)] + [('somatic', w) for w in (30, 60, 90, 120)]:
        sub = cells if other == 'all' else cells[cells['cell.type'] != 'Germline']
        settings = dict(comparator=other, minutes=width)
        rows = []
        type_rows = {}

        def rates(idx):
            y = X[idx].sum(axis=0)
            library = depth[idx].sum()
            assert y.sum() > 0
            # Second normalization is restricted to the assayed gene panel.
            return np.stack([y * 1e6 / library, y * 1e6 / y.sum()])

        for (batch, start), block in sub.groupby(['batch', (sub['embryo.time'] // width) * width]):
            gut = block['cell.type'].eq('Intestine')
            i, o = block.index[gut], block.index[~gut]
            if min(len(i), len(o)) < 10:
                continue
            ri, ro = rates(i), rates(o)
            rows.append((batch, len(i), len(o), ri, ro))
            for gene, j in zip(FOCUS, focus):
                strata.append(dict(**settings, gene=gene, batch=batch, minute_start=int(start),
                                   n_int=len(i), n_other=len(o), umi_int=int(X[i, j].sum()),
                                   umi_other=int(X[o, j].sum()), library_int=depth[i].sum(),
                                   library_other=depth[o].sum(), int_cpm=ri[0, j], other_cpm=ro[0, j],
                                   int_panel_cpm=ri[1, j], other_panel_cpm=ro[1, j]))
            if other == 'somatic' and width == 60:
                for name, group in block[~gut].groupby('cell.type'):
                    if len(group) < 10:
                        continue
                    u = group.index
                    type_rows.setdefault(name, []).append((batch, len(i), len(u), ri, rates(u)))
                    typed_counts.append(pd.DataFrame(dict(gene=symbols, cell_type=name, batch=batch,
                        minute_start=int(start), n_int=len(i), n_other=len(u), umi_int=X[i].sum(axis=0),
                        umi_other=X[u].sum(axis=0), library_int=depth[i].sum(), library_other=depth[u].sum(),
                        panel_int=X[i].sum(), panel_other=X[u].sum())))

        def summarize(records):
            batch, n_i, n_o, ri, ro = zip(*records)
            a = np.average(ri, axis=0, weights=n_i)
            b = np.average(ro, axis=0, weights=n_i)
            count = np.sum(np.array(ro) > np.array(ri), axis=0)
            size = dict(n_strata=len(n_i), n_batch=len(set(batch)), n_int=sum(n_i), n_other=sum(n_o))
            return a, b, count, size

        def details(a, b, count, j):
            return dict(int_cpm=a[0, j], other_cpm=b[0, j], higher=count[0, j],
                        int_panel_cpm=a[1, j], other_panel_cpm=b[1, j], panel_higher=count[1, j])

        a, b, count, size = summarize(rows)
        if other == 'all':
            ref = pd.read_csv(ATLAS / 'results/tissue_genes.csv').set_index('gene').loc[symbols]
            np.testing.assert_allclose(a[0], ref.gut, rtol=1e-9)
            np.testing.assert_allclose(b[0], ref.others, rtol=1e-9)
            np.testing.assert_array_equal(count[0], ref.n_higher)
        loo = []
        for omit in sorted(set(item[0] for item in rows)):
            ai, bi, _, _ = summarize([item for item in rows if item[0] != omit])
            loo.append(bi[0, focus] / ai[0, focus])
        for j, gene in enumerate(symbols):
            extra = {}
            if gene in FOCUS:
                folds = np.array(loo)[:, FOCUS.index(gene)]
                extra = dict(min_loo_fold=min(folds), max_loo_fold=max(folds))
            summary.append(dict(**settings, gene=gene, **size, **details(a, b, count, j), **extra))
        if type_rows:
            type_wins = np.zeros((2, len(symbols)), dtype=int)
            individual_wins = np.zeros_like(type_wins)
            for name, recs in sorted(type_rows.items()):
                ta, tb, tc, ts = summarize(recs)
                type_wins += tb > ta
                individual_wins += tc
                for j, gene in enumerate(symbols):
                    types.append(dict(gene=gene, cell_type=name, **ts, **details(ta, tb, tc, j)))
            for j, gene in enumerate(symbols):
                by_gene.append(dict(gene=gene, **size, **details(a, b, count, j),
                                    eligible_types=len(type_rows), higher_types=type_wins[0, j],
                                    panel_higher_types=type_wins[1, j],
                                    type_strata=sum(map(len, type_rows.values())),
                                    higher_type_strata=individual_wins[0, j],
                                    panel_higher_type_strata=individual_wins[1, j]))
    out = {key + '.csv': pd.DataFrame(val) for key, val in [('comparisons', summary),
          ('strata', strata), ('cell_types', types), ('somatic_genes', by_gene)]}
    out['type_stratum_counts.csv.gz'] = pd.concat(typed_counts, ignore_index=True)
    assert len(out['comparisons.csv']) == 5*265 and len(out['somatic_genes.csv']) == 265
    assert len(out['cell_types.csv']) == 265*33 and len(out['type_stratum_counts.csv.gz']) == 265*333
    # Rebuild the type-level contrasts a second way, using only the integer
    # counts exported for each stratum. Each side has the same stratum weights.
    raw = out['type_stratum_counts.csv.gz'].copy()
    for denominator, label in [('library', ''), ('panel', 'panel_')]:
        a, b = raw.umi_int, raw.umi_other
        x, y = raw[denominator+'_int'], raw[denominator+'_other']
        raw['higher'] = b*x > a*y
        raw['contrast'] = (b/y-a/x) * raw.n_int
        t = raw.groupby(['gene','cell_type']).agg(higher=('higher','sum'),
                weighted=('contrast','sum'), n=('n_int','sum'))
        u = out['cell_types.csv'].set_index(['gene','cell_type']).reindex(t.index)
        np.testing.assert_array_equal(t.higher, u[label+'higher'])
        np.testing.assert_allclose(t.weighted/t.n*1e6, u['other_'+label+'cpm'] -
                                   u['int_'+label+'cpm'], atol=1.e-10)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    for name, frame in run().items():
        path = ROOT / name
        if args.write:
            compression = dict(method='gzip', mtime=0) if name.endswith('.gz') else None
            frame.to_csv(path, index=False, float_format='%.13g', compression=compression)
        else:
            pd.testing.assert_frame_equal(pd.read_csv(path), frame, check_dtype=False, atol=1e-10, rtol=1e-10)
        print(('Wrote' if args.write else 'Verified'), path.name, len(frame))
