"""Timing of protein onset in families with and without the cognate transcript at the founder position.

Run "python -B molecular/timing.py" from Analysis/ after atlas/profiles.py.

For every family that gains a reporter from a negative founder, the delay is the number of
cell divisions between the founder and the first cell from which the signal persists to an
endpoint (the earliest onset among the gained endpoints of the family, atlas/inputs/onsets.csv.gz).
A delay of one means that at least one daughter of the founder is positive. Founder positions
are scored for the cognate transcript in the lineage-mapped RNA atlas with the rules of the article.

timing.csv        pooled and gene-averaged delays for both kinds of families, six RNA rules, two panels
timing_genes.csv  per-gene values under the primary rule
timing_families.csv  one row per gaining family under the primary rule
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'transcriptome'))
from transcriptome import Atlas, RULES, parent

PRIMARY = 'detected 10%'
DRAWS = 9999


def divisions(cell, founder):
    n = 0
    while cell != founder:
        cell, n = parent(cell), n+1
        assert cell, (cell, founder)
    return n


def interval(v, rng):
    v = np.asarray(v, float)
    return np.quantile(v[rng.integers(0, len(v), (DRAWS, len(v)))].mean(1), [.025, .975])


def main():
    a = Atlas()
    p = pd.read_csv(ROOT/'atlas/results/profiles.csv').set_index('file')
    d = pd.read_csv(ROOT/'atlas/inputs/onsets.csv.gz')
    column = {c: j for j, c in enumerate(a.x.cell)}
    gene = {g.upper(): i for i, g in enumerate(a.gene)}
    branch = a.x.set_index('cell').branch
    d = d.assign(gene=d.file.map(p.gene), R=d.file.map(p.R))
    d = d[d.founder.isin(column)].copy()
    d['delay'] = [divisions(c, f) for c, f in zip(d.onset, d.founder)]
    d['depth'] = [divisions(c, f) for c, f in zip(d.cell, d.founder)]
    assert (d.delay >= 1).all() and (d.delay <= d.depth).all()
    fam = d.groupby(['gene', 'file', 'R', 'founder']).agg(gains=('cell', 'size'), delay=('delay', 'min'), depth=('depth', 'max')).reset_index()
    fam['branch'] = fam.founder.map(branch)
    fam['first'] = fam.delay == 1
    rows = []
    for rule in RULES:
        X, _ = a.calls(rule)
        fam['rna'] = [bool(X[gene[g], column[c]]) for g, c in zip(fam.gene, fam.founder)]
        for panel, low in [('positive founders', 1), ('all series', 0)]:
            u = fam[fam.R >= low]
            w = u.groupby(['gene', 'rna']).delay.mean().unstack().dropna()
            s = u.groupby(['gene', 'rna'])['first'].mean().unstack().dropna()
            gap = w[True]-w[False]
            rng = np.random.default_rng(11)
            lo, hi = interval(gap, rng)
            # Families of the same gene, series and lineage branch.
            c = u.groupby(['gene', 'file', 'branch', 'rna']).delay.agg(['mean', 'size']).unstack().dropna()
            weight = c['size'][True]*c['size'][False]
            near = ((c['mean'][True]-c['mean'][False])*weight).groupby('gene').sum()/weight.groupby('gene').sum()
            # Families with the same number of recorded generations.
            e = u.groupby(['gene', 'depth', 'rna']).delay.agg(['mean', 'size']).unstack().dropna()
            weight = e['size'][True]*e['size'][False]
            same = ((e['mean'][True]-e['mean'][False])*weight).groupby('gene').sum()/weight.groupby('gene').sum()
            rows.append(dict(panel=panel, rule=rule, families=len(u), families_rna=int(u.rna.sum()),
                             first_rna=u[u.rna]['first'].mean(), first_other=u[~u.rna]['first'].mean(),
                             delay_rna=u[u.rna].delay.mean(), delay_other=u[~u.rna].delay.mean(),
                             genes=len(w), gene_delay_rna=w[True].mean(), gene_delay_other=w[False].mean(),
                             gene_first_rna=s[True].mean(), gene_first_other=s[False].mean(),
                             difference=gap.mean(), low=lo, high=hi, genes_earlier=int((gap < 0).sum()), genes_later=int((gap > 0).sum()),
                             p=wilcoxon(gap[gap != 0]).pvalue,
                             branch_genes=len(near), branch_difference=near.mean(), branch_earlier=int((near < 0).sum()),
                             branch_later=int((near > 0).sum()), branch_p=wilcoxon(near[near != 0]).pvalue,
                             depth_genes=len(same), depth_difference=same.mean(), depth_earlier=int((same < 0).sum()),
                             depth_later=int((same > 0).sum()), depth_p=wilcoxon(same[same != 0]).pvalue))
            if rule == PRIMARY and panel == 'positive founders':
                g = w.rename(columns={True: 'delay_rna', False: 'delay_other'}).join(s.rename(columns={True: 'first_rna', False: 'first_other'}))
                n = u.groupby(['gene', 'rna']).size().unstack().loc[g.index]
                g['families_rna'], g['families_other'] = n[True].astype(int), n[False].astype(int)
                g.reset_index().to_csv(HERE/'timing_genes.csv', index=False, float_format='%.11g')
                u.drop(columns=['R']).assign(rna=u.rna.astype(int), first=u['first'].astype(int)).to_csv(HERE/'timing_families.csv', index=False)
    r = pd.DataFrame(rows).sort_values('panel', ascending=False, kind='stable').reset_index(drop=True)
    r.to_csv(HERE/'timing.csv', index=False, float_format='%.11g')
    print(r[['panel', 'rule', 'families', 'families_rna', 'first_rna', 'first_other', 'genes', 'gene_delay_rna', 'gene_delay_other',
             'genes_earlier', 'genes_later', 'p', 'branch_difference', 'branch_p', 'depth_difference', 'depth_p']].round(4).to_string(index=False))
    z = r[(r.panel == 'positive founders') & (r.rule == PRIMARY)].iloc[0]
    assert np.isclose(z.difference, z.gene_delay_rna - z.gene_delay_other)
    assert z.low <= z.high and 0 <= z.p <= 1


if __name__ == '__main__':
    main()
