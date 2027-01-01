"""What precedes the recorded protein gains: onsets of expression and transcripts in the founders.

python -B atlas/origins.py
onsets.csv       gained endpoints, separate onsets of detectable protein after the first landmark
                 and families with gains, for every series and three definitions of an onset
founder_rna.csv  cognate transcripts in negative founders under six rules of transcript expression:
                 share of gained endpoints whose founder contains the transcript, and share of
                 founders with the transcript among families that gain the protein and among
                 other families, pooled and averaged by gene (95% intervals from 9,999 resamples of
                 genes, two-sided Wilcoxon signed-rank test), and the mean difference between the
                 two shares when only families of the same lineage branch are compared
founder_genes.csv  the two shares for every gene with both kinds of families (primary rule)
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(HERE), str(ROOT/'transcriptome')]
from profiles import output
from transcriptome import RULES, Atlas


def within_branches(v):
    """Mean difference per gene between families that gain and other families of the same branch."""
    c = v.groupby(['gene', 'file', 'branch', 'gain']).rna.agg(['mean', 'size']).unstack().dropna()
    weight = c['size'][True]*c['size'][False]
    gap = (c['mean'][True]-c['mean'][False])*weight
    return gap.groupby('gene').sum()/weight.groupby('gene').sum()


def main():
    d = pd.read_csv(HERE/'inputs/onsets.csv.gz')
    p = pd.read_csv(HERE/'results/profiles.csv').set_index('file')
    assert (d.groupby('file').size().reindex(p.index, fill_value=0) == p['T']).all()
    rows = []
    for f, q in d.groupby('file'):
        k = q.groupby('founder').agg(gains=('cell', 'size'), onsets=('onset', 'nunique'), frame=('onset_frame', 'nunique'), early=('founder_frame', 'first'))
        many = k[k.gains > 1]
        rows.append(dict(file=f, gene=p.gene[f], R=p.R[f], gains=len(q), onsets=k.onsets.sum(), onsets_frame=k.frame.sum(), families=len(k), certified_families=p.L1[f],
                         several=len(many), several_onsets=(many.onsets > 1).sum(), several_onsets_frame=(many.frame > 1).sum(), several_onsets_founder=((many.frame > 1) & (many.early == 0)).sum()))
    s = pd.DataFrame(rows)
    assert (s.certified_families <= s.families).all() and (s.families <= s.onsets_frame).all() and (s.onsets_frame <= s.onsets).all() and (s.onsets <= s.gains).all()
    output(s, 'onsets')

    a = Atlas()
    gene = {g.upper(): i for i, g in enumerate(a.gene)}
    column = {c: j for j, c in enumerate(a.x.cell)}
    q = d.assign(gene=d.file.map(p.gene), R=d.file.map(p.R))
    q = q[q.founder.isin(column)]
    m = pd.read_csv(HERE/'results/family_map.csv', keep_default_na=False)
    m = m[(m.call == 0) & (m['size'] > 0) & m.founder.isin(column)]
    m = m.assign(gene=m.file.map(p.gene), R=m.file.map(p.R), gain=m.positive > 0)
    rows = []
    for rule in RULES:
        X, _ = a.calls(rule)
        state = lambda v: [bool(X[gene[g], column[c]]) for g, c in zip(v.gene, v.founder)]
        q, m = q.assign(rna=state(q)), m.assign(rna=state(m))
        for panel, low in [('positive founders', 1), ('all series', 0)]:
            u, v = q[q.R >= low], m[m.R >= low]
            pooled = v.groupby('gain').rna.mean()
            w = v.groupby(['gene', 'gain']).rna.mean().unstack().dropna()
            gap, near = w[True]-w[False], within_branches(v)
            draw = np.random.default_rng(5).integers(0, len(w), (9999, len(w)))
            span = {k: np.quantile(w[k].to_numpy()[draw].mean(1), [.025, .975]) for k in (True, False)}
            rows.append(dict(panel=panel, rule=rule, gains=len(u), gains_with_transcript=int(u.rna.sum()), share=u.rna.mean(),
                             families_gaining=pooled[True], families_other=pooled[False], genes=len(w), gene_mean_gaining=w[True].mean(), gaining_low=span[True][0], gaining_high=span[True][1],
                             gene_mean_other=w[False].mean(), other_low=span[False][0], other_high=span[False][1],
                             genes_higher=int((gap > 0).sum()), genes_lower=int((gap < 0).sum()), p=wilcoxon(gap[gap != 0]).pvalue,
                             branch_genes=len(near), branch_difference=near.mean(), branch_genes_higher=int((near > 0).sum()), branch_genes_lower=int((near < 0).sum()), branch_p=wilcoxon(near[near != 0]).pvalue))
            if panel == 'positive founders' and rule == 'detected 10%':
                output(w.rename(columns={True: 'gaining', False: 'other'}).reset_index(), 'founder_genes')
    r = pd.DataFrame(rows).sort_values('panel', ascending=False, kind='stable').reset_index(drop=True)
    output(r, 'founder_rna')
    t = s[s.R > 0]
    print(t[['gains', 'onsets', 'onsets_frame', 'families', 'certified_families', 'several', 'several_onsets', 'several_onsets_frame', 'several_onsets_founder']].sum().to_string())
    print(r.round(3).to_string(index=False))


if __name__ == '__main__':
    main()
