"""Protein gains from founder positions with a positive cognate RNA annotation.

Run "python -B molecular/analysis.py" from Analysis/ after atlas/profiles.py
and atlas/rna.py. Inputs are the protein landmarks and the lineage-annotated
RNA atlas used in the article. Each reporter series is a separate record.
This program uses no shared embryo identifiers between the two assays.

summary.csv: 96 primary reporter profiles under six RNA definitions.
profiles.csv: primary per-profile margins, lower bounds and linked counts.
branches.csv: the same counts for each branch, including sorted family counts.
sisters.csv: every eligible pair with sister-specific annotations and calls.
sister_summary.csv: gene-balanced concordance, bootstrap and permutation controls.
sister_genes.csv: per-gene contributions to the sister analysis.
"""
from pathlib import Path
import sys
from itertools import combinations, combinations_with_replacement
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'transcriptome'))
from transcriptome import Atlas, RULES, parent
sys.path.insert(0, str(ROOT))
from lineagebounds import marker_gains


def save(df, name):
    df.to_csv(HERE/(name+'.csv'), index=False, float_format='%.11g')


def minimum(sorted_positive, d, r):
    """Family vector includes zeros, d RNA-positive and r potentially protein-positive."""
    return marker_gains(sorted_positive,d,r)


def check_small():
    """Enumerate all placements of both margins on all small multisets."""
    for n in range(1, 6):
        subsets = [[set(t) for t in combinations(range(n), k)] for k in range(n+1)]
        for t in combinations_with_replacement(range(4), n):
            for d, sites in enumerate(subsets):
                for r, allowed in enumerate(subsets):
                    best = min(sum(t[i] for i in a-b) for a in sites for b in allowed)
                    assert minimum(t, d, r) == best


def load():
    a = Atlas()
    p = pd.read_csv(ROOT/'atlas/results/profiles.csv')
    m = pd.read_csv(ROOT/'atlas/results/family_map.csv', keep_default_na=False)
    m = m.merge(p[['file', 'gene', 'R']], on='file', validate='m:1')
    m = m.merge(a.x[['cell', 'annotation']], left_on='founder', right_on='cell',
                how='left', validate='m:1').fillna('')
    assert not m.duplicated(['file', 'founder']).any()
    # Only positions in the RNA reference with >=10 cells are eligible.
    # A missing match supports no RNA-positive call.
    m['ix'] = [a.index.get(label, -1) for label in m.annotation]
    m['ig'] = m.gene.map({g.upper(): i for i, g in enumerate(a.gene)})
    assert not m.ig.isna().any()
    assert (m.groupby('file').size().sort_index() == p.set_index('file').n.sort_index()).all()
    assert np.all(m['size'] >= m.positive + m.negative)
    valid = m.ix >= 0
    assert np.all(a.cells[m.ix[valid]] >= 10)
    i, j = m.loc[valid, 'ig'].to_numpy(), m.loc[valid, 'ix'].to_numpy()
    m.loc[valid, 'rate'] = a.detected[i, j]/a.cells[j]
    m.loc[valid, 'cpm'] = 1e6*a.umi[i, j]/a.depth[j]
    for rule, (kind, threshold) in RULES.items():
        m[rule] = False
        m.loc[valid, rule] = (a.detected[i, j] >= 3) & (m.loc[valid, kind].to_numpy() >= threshold)
    return a, p, m


def record(q, rule):
    t = q.positive.to_numpy()
    ordered = sorted(t.tolist())
    neg = q.call.to_numpy() == 0
    rna = q[rule].to_numpy(bool)
    d, r, k = int(rna.sum()), int((~neg).sum()), int(sum(neg & rna))
    m = minimum(ordered, d, r)
    paired = marker_gains(ordered,d,r,paired=k)
    linked = t[neg & rna].sum()
    assert 0 <= m <= paired <= linked <= t[neg].sum()
    return dict(N=len(q), R=r, unresolved=(q.call < 0).sum(), RNA_covered=(q.ix >= 0).sum(),
                D=d, forced=max(0, d-r), paired_founders=k, positives=t.sum(),
                gains=t[neg].sum(), covered_gains=t[neg & (q.ix.to_numpy() >= 0)].sum(),
                margins=m, paired=paired, linked=linked)


def bounds(p, m):
    # Include every founder position, even if its family is empty or its RNA call is missing.
    rows, details = [], []
    for f, q in m[m.R > 0].groupby('file', sort=True):
        gene = q.gene.iloc[0]
        blocks = list(q.groupby('branch', sort=True))
        for rule in RULES:
            total = record(q, rule)
            sums = dict(margins=0, paired=0, linked=0)
            for b, v in blocks:
                s = record(v, rule)
                for key in sums:
                    sums[key] += s[key]
                if rule == 'detected 10%':
                    details.append(dict(file=f, gene=gene, branch=b, **s,
                                        counts_ascending=' '.join(map(str, sorted(v.positive)))))
            assert total['margins'] <= sums['margins'] <= sums['paired'] <= sums['linked']
            assert total['paired'] <= sums['paired'] and total['linked'] == sums['linked']
            rows.append(dict(file=f, gene=gene, rule=rule, **total,
                             branch_margins=sums['margins'], branch_paired=sums['paired']))
    full = pd.DataFrame(rows)
    profiles = full[full.rule == 'detected 10%'].drop(columns='rule')
    assert len(profiles) == 96 and profiles.gains.sum() == 5120
    for k, col in [('N','n'), ('R','R'), ('positives','B'), ('gains','T')]:
        assert (profiles.set_index('file')[k] == p.set_index('file').loc[profiles.file, col]).all()
    summary = []
    for rule, q in full.groupby('rule', sort=False):
        cols = ['gains', 'covered_gains', 'margins', 'branch_margins', 'paired', 'branch_paired', 'linked']
        summary.append(dict(rule=rule, profiles=len(q), genes=q.gene.nunique(), **q[cols].sum().to_dict(),
                            margins_nonzero=(q.margins > 0).sum(), branch_nonzero=(q.branch_margins > 0).sum(),
                            branch_genes=q.loc[q.branch_margins > 0, 'gene'].nunique()))
    tab = pd.DataFrame(summary)
    save(tab, 'summary')
    save(profiles, 'profiles')
    save(pd.DataFrame(details), 'branches')
    print(tab.to_string(index=False))


def sister_pairs(m):
    # Exactly one of two sister founders has a positive descendant. Require distinct
    # RNA annotations and a resolved call for every retained descendant on both sides.
    good = (m.call == 0) & (m.ix >= 0) & (m['size'] > 0) & (m['size'] == m.positive + m.negative)
    keys = ['file', 'gene', 'R', 'branch', 'parent', 'ig']
    fields = ['founder', 'annotation', 'ix', 'size', 'positive', 'positive_names', 'cpm', 'rate', 'rna']
    v = m[good].rename(columns={'detected 10%':'rna'}).copy()
    v['parent'] = v.founder.map(parent)
    v = v[keys + fields]
    assert v.groupby(['file','parent']).size().max() == 2
    z = v[v.positive > 0].merge(v[v.positive == 0], on=keys, suffixes=('_gain', '_other'))
    z = z[z.ix_gain != z.ix_other].sort_values(['gene', 'file', 'parent']).reset_index(drop=True)
    z['same_size'] = z.size_gain == z.size_other
    z['literal'] = (z.founder_gain == z.annotation_gain) & (z.founder_other == z.annotation_other)
    z['pair'] = [' | '.join(sorted((l, r))) for l, r in zip(z.annotation_gain, z.annotation_other)]
    save(z.drop(columns=['ig','ix_gain','ix_other','positive_other','positive_names_other']), 'sisters')
    return z


def sister_stats(z, a):
    """Weight every unordered annotation pair equally within each gene.

    Collapse duplicated sister comparisons (replicate series and positions sharing
    annotations), then weight each gene equally. Reassign the complete RNA vector
    across eligible genes in each permutation, retaining all protein comparisons.
    """
    summary, individual = [], []
    for panel, selected in [('positive founders', z.R > 0), ('all series', z.R >= 0)]:
        for subset, keep in [('all', z.R >= 0), ('equal size', z.same_size), ('exact names', z.literal)]:
            v = z[selected & keep].copy()
            gs = v[['gene','ig']].drop_duplicates().sort_values('gene')
            ix = gs.ig.to_numpy()
            g = gs.gene.to_numpy()
            n = len(g)
            pair = v.groupby(['gene','pair'], sort=True)
            inv = pair.ngroup().to_numpy()
            ng = np.bincount(inv)
            u = pair.size().reset_index(name='comparisons')
            gene_index = pd.Index(g).get_indexer(u.gene)
            freq = np.bincount(gene_index)
            for method in ['cpm', 'rate', 'binary']:
                def value(side):
                    j = v['ix_'+side].to_numpy()
                    mat = np.ix_(ix, j)
                    if method == 'cpm':
                        return (a.umi[mat]*1e6/a.depth[j]).T
                    rate = a.detected[mat]/a.cells[j]
                    if method == 'rate':
                        return rate.T
                    return ((a.detected[mat] >= 3) & (rate >= .10)).T
                left, right = value('gain'), value('other')
                score = (left > right).astype(float) + .5*(left == right)
                pairs = np.zeros((len(ng), n))
                np.add.at(pairs, inv, score)
                matrix = np.zeros((n, n))
                np.add.at(matrix, gene_index, pairs/ng[:,None])
                matrix /= freq[:,None]
                obs = np.diag(matrix)
                seed = np.random.default_rng(304621)
                draws = seed.integers(n, size=(9999, n))
                low, high = np.quantile(obs[draws].mean(1), [.025, .975])
                idx = np.arange(n)
                null = np.array([matrix[idx, seed.permutation(n)].mean() for _ in range(9999)])
                probs = (1 + sum(null >= obs.mean()-1e-12))/10000
                summary.append(dict(panel=panel, subset=subset, measure=method, comparisons=len(v),
                                    pairs=len(u), genes=n, concordance=obs.mean(), low=low, high=high,
                                    perm_mean=null.mean(), perm975=np.quantile(null, .975), p_upper=probs))
                for i, gene in enumerate(g):
                    individual.append(dict(panel=panel, subset=subset, measure=method, gene=gene,
                                           pairs=freq[i], concordance=obs[i], shuffle_mean=matrix[i,:].mean()))
    s = pd.DataFrame(summary)
    save(s, 'sister_summary')
    save(pd.DataFrame(individual), 'sister_genes')
    print(s.to_string(index=False))


if __name__ == '__main__':
    check_small()
    atlas, profiles, families = load()
    bounds(profiles, families)
    sister_stats(sister_pairs(families), atlas)
