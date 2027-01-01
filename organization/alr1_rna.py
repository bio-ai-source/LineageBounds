"""alr-1 transcripts at the founder positions of the families that gain ALR-1 in two strains.

Run "python -B organization/alr1_rna.py" from Analysis/ after organization/alleles.py and atlas/rna.py.

The 92 founders that are ALR-1 negative and retain descendants in both reporter strains are
matched by name to the lineage-mapped RNA atlas (GSE126954). A founder position is RNA positive
under the rules of the article. Because one RNA annotation can cover several symmetric cells,
the comparison is made for founder positions and again for distinct annotations.

alr1_rna.csv          one row per shared founder: reporter fractions, annotation, RNA values
alr1_rna_summary.csv  recurrent families against the other shared families, six RNA rules
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'transcriptome'))
from transcriptome import Atlas, RULES

GENE = 'alr-1'
STRAINS = ('RW10757', 'SYS139')


def table(group, rna):
    """Rows: families in the group or not. Columns: RNA positive or not."""
    group, rna = np.asarray(group, bool), np.asarray(rna, bool)
    return [[int((group & rna).sum()), int((group & ~rna).sum())], [int((~group & rna).sum()), int((~group & ~rna).sum())]]


def main():
    a = Atlas()
    f = pd.read_csv(HERE/'alr1_families.csv')
    f = f[(f.call_RW10757 == 0) & (f.call_SYS139 == 0) & (f.size_RW10757 > 0) & (f.size_SYS139 > 0)].copy()
    assert len(f) == 92
    f['any'] = (f.fraction_RW10757 > 0) & (f.fraction_SYS139 > 0)
    f['majority'] = (f.fraction_RW10757 > .5) & (f.fraction_SYS139 > .5)
    assert f['any'].sum() == 11 and f.majority.sum() == 6
    x = a.x.set_index('cell')
    f = f[f.founder.isin(x.index)].copy()
    f['annotation'] = f.founder.map(x.annotation)
    i, j = list(a.gene).index(GENE), [a.index[v] for v in f.annotation]
    f['cells'] = a.cells[j]
    f['detected'] = a.detected[i, j]
    f['rate'] = a.detected[i, j]/a.cells[j]
    f['cpm'] = 1e6*a.umi[i, j]/a.depth[j]
    column = {c: k for k, c in enumerate(a.x.cell)}
    link = a.link[a.read]
    rows = []
    for rule in RULES:
        X, Y = a.calls(rule)
        f[rule] = [bool(X[i, column[c]]) for c in f.founder]
        # Endpoints of the shared families with an RNA annotation.
        end = pd.DataFrame(dict(founder=a.x.cell.to_numpy()[link], rna=Y[i]))
        end = end[end.founder.isin(f.founder)]
        for group in ('majority', 'any'):
            t = table(f[group], f[rule])
            # One vote per annotation. An annotation belongs to the group if one of its founders does.
            g = f.groupby('annotation').agg(group=(group, 'max'), rna=(rule, 'max'))
            u = table(g.group, g.rna)
            e = table(end.founder.isin(f.founder[f[group]]), end.rna)
            rows.append(dict(rule=rule, families=group, founders=len(f), in_group=t[0][0]+t[0][1], group_rna=t[0][0], other_rna=t[1][0],
                             p=fisher_exact(t, alternative='greater').pvalue,
                             annotations=len(g), group_annotations=u[0][0]+u[0][1], group_annotations_rna=u[0][0], other_annotations_rna=u[1][0],
                             annotation_p=fisher_exact(u, alternative='greater').pvalue,
                             endpoints=len(end), group_endpoints=e[0][0]+e[0][1], group_endpoints_rna=e[0][0], other_endpoints_rna=e[1][0],
                             endpoint_p=fisher_exact(e, alternative='greater').pvalue))
    s = pd.DataFrame(rows)
    keep = ['branch', 'founder', 'fraction_RW10757', 'fraction_SYS139', 'any', 'majority', 'annotation', 'cells', 'detected', 'rate', 'cpm', *RULES]
    out = f[keep].copy()
    for c in ['any', 'majority', *RULES]:
        out[c] = out[c].astype(int)
    out.to_csv(HERE/'alr1_rna.csv', index=False, float_format='%.6g')
    s.to_csv(HERE/'alr1_rna_summary.csv', index=False, float_format='%.6g')
    print(s.to_string(index=False))
    z = s[(s.rule == 'detected 10%') & (s.families == 'majority')].iloc[0]
    assert (z.founders, z.in_group, z.group_rna, z.other_rna) == (87, 6, 5, 7)


if __name__ == '__main__':
    main()
