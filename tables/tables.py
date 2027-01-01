"""Write Table 1 and Supplemental Tables S1 to S12 from the result files of the package.

python tables/tables.py [OUTPUT_FOLDER]
Each table is written as CSV with full values and as rows formatted for LaTeX.
"""
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import re
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT/'tables/output'


def read(name):
    return pd.read_csv(ROOT/name)


def count(x):
    return f'{x:,.0f}'


def percent(x):
    return str(Decimal(repr(float(100*x))).quantize(Decimal("0.1"), ROUND_HALF_UP))


def save(name, table, rows):
    table.to_csv(OUT/f'{name}.csv', index=False)
    (OUT/f'{name}.tex').write_text('\n'.join(' & '.join(r)+r'\\' for r in rows)+'\n')


def ladder():
    d = read('transcriptome/results/ladder.csv').pivot(index='record', columns='panel', values=['certified', 'recorded', 'share'])
    panels, records = ['protein', 'promoter', 'transcriptome'], ['sizes', 'occupied', 'branch_sizes', 'families', 'branches']
    rows = [[r]+[f"{count(d['certified', p][r])} ({100*d['share', p][r]:.1f})" for p in panels] for r in records]
    s = read('shared/summary.csv').iloc[0]
    for variant in ['shared', 'shared_branch']:
        records.append(variant)
        d.loc[variant, ('certified', 'transcriptome')] = s[variant]
        d.loc[variant, ('recorded', 'transcriptome')] = s.linked
        d.loc[variant, ('share', 'transcriptome')] = s[variant+'_share']
        rows.append([variant.replace('_',' '), '--', '--', f"{count(s[variant])} ({100*s[variant+'_share']:.1f})"])
    rows.append(['recorded']+[count(d['recorded', p]['sizes']) for p in panels])
    d.columns = ['_'.join(c) for c in d.columns]
    info = [
       ['Family sizes', r'$H=[P-\sum_{j\le R}g_{[j]}]_+$'],
       ['Sizes and occupancy', r'$\max\{H,L_1\}$'],
       ['Sizes and branches', r'$\sum_b H_b$'],
       ['Family states', r'$G=P-\sum_{j\le R}t_{[j]}$'],
       ['States and branches', r'$\sum_b G_b$'],
       [r'\addlinespace'+'\nShared assignment', r'$G_{\rm shared}$'],
       ['Shared within branches', r'$\sum_b G_{{\rm shared},b}$'],
       [r'\midrule'+'\nLinked reference', '']]
    rows = [desc + ['---' if v == '--' else v for v in row[1:]] for desc,row in zip(info, rows, strict=True)]
    save('Table_1', d.loc[records].reset_index(), rows)


def minima():
    files = ['PAL-1_RW10993.csv', 'DVE-1_SYS165.csv', 'TLP-1_SYS107.csv', 'PHA-4_RW10425.csv', 'HLH-2_SYS1049.csv', 'LAG-1_SYS671.csv', 'ZTF-6_SYS464.csv']
    d = read('atlas/results/profiles.csv').set_index('file').loc[files]
    span = read('atlas/results/definitions.csv').groupby('file').G.agg(['min', 'max']).loc[files]
    d = d[['gene', 'R', 'B', 'A', 'H', 'G', 'branches_G', 'T', 'L1', 'linked_families']].join(span)
    d.columns = ['protein', 'R', 'P', 'A', 'H', 'G', 'G_branches', 'recorded', 'L1', 'recorded_families', 'G_lowest', 'G_highest']
    save('Supplemental_Table_S1', d.reset_index(), [[r.protein]+[count(x) for x in (r.R, r.P, r.A, r.H, r.G, r.G_branches, r.recorded, r.L1, r.recorded_families)]
                                                      + [f'{r.G_lowest}--{r.G_highest}'] for r in d.itertuples()])


def allowances():
    d = read('atlas/results/allowances.csv')
    w = d.pivot(index=['founders', 'endpoint_rate'], columns='panel', values='share')
    rows = [[str(u), f'{100*q:g}']+[f'{100*w.loc[(u, q), p]:.1f}' for p in ('protein', 'promoter', 'transcriptome')] for u, q in w.index]
    save('Supplemental_Table_S2', d, rows)


def concentration():
    c = read('organization/concentration.csv').query('weight == 2 and information == "anonymous" and passes == 1')
    s = read('organization/sensitivity.csv').groupby('file').passes.agg(['sum', 'size'])
    natural = lambda g: g.map(lambda x: re.sub(r'\d+', lambda m: m[0].zfill(6), x)) if g.name == 'gene' else g
    c = c.join(s, on='file').sort_values(['panel', 'gene', 'file'], ascending=[False, True, True], key=natural)
    c = c[['panel', 'gene', 'strain', 'file', 'deficit', 'evidence', 'sum', 'size']]
    c.columns = ['panel', 'gene', 'strain', 'file', 'shortfall', 'e_value', 'definitions_above', 'definitions']
    seen, rows = set(), []
    for r in c.itertuples():
        series = r.strain if r.panel == 'protein' else r.strain+', '+r.file[2:10]+(', '+r.file[:-4].split('_')[-1] if r.file[:-4].split('_')[-1] in ('L1', 'L2') else '')
        rows.append(['' if r.panel in seen else {'protein': 'Protein', 'promoter': 'Promoter'}[r.panel],
                     r.gene if r.panel == 'protein' else r'\gene{'+r.gene.lower().replace('b0310.2', 'B0310.2')+'}',
                     series, f'{r.shortfall:.1f}', count(r.e_value), f'{r.definitions_above}/{r.definitions}'])
        seen.add(r.panel)
    save('Supplemental_Table_S6', c, rows)


def joint():
    d = read('partial/hlh2_limits.csv')
    e = read('partial/joint_designs.csv').query('k == 30').set_index('J')
    h = read('partial/pair_design.csv').query('k == 30').set_index('J')
    d = d[d.J.isin([9, 10, 12, 15, 18, 20])].copy()
    d['power_exact'], d['power_counting'], d['power_pairs'] = d.J.map(e.joint_power), d.J.map(e.hypergeom), d.J.map(h.sampled_pair)
    power = lambda x: '--' if pd.isna(x) else f'{100*x:.1f}' if x < .9999 else '100.0'
    save('Supplemental_Table_S9', d, [[str(r.J), str(r.q), count(r.minimum_pairs), str(r.spec), str(r.cap8) if r.cap8 > 0 else '--',
                                       power(r.power_exact), power(r.power_counting), power(r.power_pairs)] for r in d.itertuples()])


def rna():
    d = read('atlas/results/rna_summary.csv').set_index('mode')
    names = {'main': 'All annotations', 'detection': 'Detection fraction instead of CPM', 'depth50': 'At least 50 cells per annotation',
             'positive_start': 'Series with positive founders', 'literal': 'Annotations matching a single cell', 'within_branch': 'Pairs within a branch',
             'within_family': 'Pairs within a family', 'family_literal': 'Pairs within a family, single cells', 'family_positive_start': 'Pairs within a family, positive founders'}
    save('Supplemental_Table_S7', d.loc[list(names)].reset_index(),
         [[names[r.Index], str(r.profiles), str(r.genes), f'{r.mean:.3f}', f'{r.bootlow:.3f}--{r.boothigh:.3f}', str(r.above), f'{r.permmean:.3f}']
          for r in d.loc[list(names)].itertuples()])


def gene_pair():
    d = read('shared/pal_hlh.csv')
    names = {'detected 10%': r'10\% (primary)', 'detected 5%': r'5\%', 'detected 20%': r'20\%',
             'at least 25 CPM':'25 CPM','at least 50 CPM':'50 CPM','at least 100 CPM':'100 CPM'}
    assert len(d)==6 and (d.joint_minimum-d.separate_sum==d.increase).all()
    save('Supplemental_Table_S4', d, [[names[r.rule]] + [str(v) for v in
          (r.pal1_minimum, r.hlh1_minimum, r.separate_sum, r.joint_minimum, r.increase, r.linked_total)]
          for r in d.itertuples()])


def estimators():
    d = read('estimators/results/scores.csv')
    keep = [('reporters', '160 reporter profiles', ['Frequency', 'Two-state model', 'Constrained two-state model', 'Parsimony']),
            ('transcriptome', '7,220 genes', ['Frequency', 'Two-state model', 'Constrained two-state model', 'LineageOT'])]
    names = {'Frequency': 'Proportional extrapolation', 'Constrained two-state model': 'Two-state model, founder constraint'}
    rows, used = [], []
    for panel, title, methods in keep:
        rows.append([r'\multicolumn{5}{@{}l}{\textit{'+title+'}}'])
        for m in methods:
            r = d[(d.panel == panel) & (d.method == m)].iloc[0]
            share = lambda x, n: f'{percent(x)} ({count(n)})' if n else '0'
            mae = f'{r.mean_error:.1f}'
            rows.append([names.get(m, m), share(r.below, r.below_units), share(r.exceed, r.exceed_units), f'{r.largest_excess:.1f}' if r.exceed_units else '--', mae])
            used.append(r)
    save('Supplemental_Table_S5', pd.DataFrame(used), rows)


def systems():
    d = read('systems/results/summary.csv')
    names = {'RA': 'Retinoic acid', 'SerumLIF': 'Serum and LIF', 'Meso': 'Mesoderm', 'cisplatin': 'HCT116, cisplatin'}
    save('Supplemental_Table_S10', d, [[names[r.arm]]+[count(x) for x in (r.founders, r.endpoints, r.sizes, r.occupied, r.families, r.recorded, r.family_minimum, r.recorded_families)]
                                      for r in d.itertuples()])


def barcoding():
    d = read('barcoding/results/summary.csv')
    names = {'neutrophil': 'Neutrophil', 'monocyte': 'Monocyte', 'basophil': 'Basophil', 'mast cell': 'Mast cell', 'megakaryocyte': 'Megakaryocyte', 'erythroid cell': 'Erythroid cell'}
    save('Supplemental_Table_S11', d, [[names[r.type], count(r.positive), count(r.positive_clones), percent(r.day2_share), percent(r.both_share), percent(r.R/r.clones), percent(r.required_share),
                                       count(r.sizes), count(r.families), count(r.contributing), f'{r.log10_evidence:.2f}']
                                      for r in d.itertuples()])


def layers():
    """Expression layers of the muscle and epidermal modules in the C lineage."""
    d = read('molecular1/cascade_summary.csv')
    order = [('RNA', 'pal-1'), ('protein', 'PAL-1'), ('RNA', 'hnd-1'), ('protein', 'HND-1'), ('RNA', 'hlh-1'), ('promoter', 'hlh-1'), ('protein', 'HLH-1'),
             ('RNA', 'unc-120'), ('protein', 'UNC-120'), ('RNA', 'myo-3'), ('RNA', 'elt-1'), ('protein', 'ELT-1'), ('RNA', 'elt-3'), ('protein', 'ELT-3'),
             ('RNA', 'nhr-25'), ('protein', 'NHR-25'), ('RNA', 'lin-26'), ('protein', 'LIN-26'), ('RNA', 'dpy-7')]
    d = pd.concat([d[(d.layer == a) & (d.gene == b)] for a, b in order])
    assert len(d) == 21
    title = {'upstream': 'Upstream activator', 'muscle': 'Muscle module', 'epidermal': 'Epidermal module'}
    rows, seen = [], set()
    for r in d.itertuples():
        if r.module not in seen:
            rows.append([r'\multicolumn{8}{@{}l}{\textit{'+title[r.module]+'}}'])
            seen.add(r.module)
        name = r'\gene{'+r.gene+'}' if r.layer != 'protein' else r.gene
        record = {'RNA': 'RNA', 'promoter': 'Promoter, '+r.source.split('_')[0][2:], 'protein': 'Protein, '+r.source.split('_')[-1]}[r.layer]
        rows.append([name, record, f'{r.muscle_founders_positive}/{r.muscle_founders}', f'{r.muscle_positive}/{r.muscle_endpoints}', str(r.muscle_gains),
                     f'{r.epidermal_founders_positive}/{r.epidermal_founders}', f'{r.epidermal_positive}/{r.epidermal_endpoints}', str(r.epidermal_gains)])
    save('Supplemental_Table_S3', d, rows)


def populations():
    """Certified new cells of each type within the two starting populations."""
    d = read('barcoding/results/populations.csv')
    names = {'neutrophil': 'Neutrophil', 'monocyte': 'Monocyte', 'basophil': 'Basophil', 'mast cell': 'Mast cell', 'megakaryocyte': 'Megakaryocyte', 'erythroid cell': 'Erythroid cell'}
    w = d[d.population != 'both'].pivot(index='type', columns='population').loc[list(names)]
    rows = [[names[t]]+[x for pop in ('LSK', 'LK') for x in (count(w['positive', pop][t]), count(w['positive_clones', pop][t]), percent(w['day2_share', pop][t]),
                                                               count(w['R', pop][t]), count(w['families', pop][t]), count(w['contributing', pop][t]))] for t in names]
    save('Supplemental_Table_S12', d, rows)


def timing():
    """Onset of protein gains in families with and without the cognate transcript at the founder."""
    d = read('molecular/timing.csv')
    rule = {'detected 10%': '10\\% detected', 'detected 5%': '5\\% detected', 'detected 20%': '20\\% detected', 'at least 25 CPM': '25 CPM', 'at least 50 CPM': '50 CPM', 'at least 100 CPM': '100 CPM'}
    rows = []
    for panel, title in [('positive founders', 'Series with positive founders'), ('all series', 'All series')]:
        rows.append([r'\multicolumn{9}{@{}l}{\textit{'+title+'}}'])
        for r in d[d.panel == panel].itertuples():
            rows.append([rule[r.rule], f'{count(r.families_rna)}/{count(r.families)}', f'{percent(r.first_rna)} / {percent(r.first_other)}', str(r.genes),
                         f'{r.gene_delay_rna:.2f} / {r.gene_delay_other:.2f}', f'${r.difference:.2f}$ (${r.low:.2f}$ to ${r.high:.2f}$)', f'{r.genes_earlier}/{r.genes_later}',
                         f'${r.branch_difference:.2f}$', f'${r.depth_difference:.2f}$'])
    save('Supplemental_Table_S8', d, rows)


if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    for make in (ladder, minima, allowances, layers, gene_pair, estimators, concentration, rna, timing, joint, systems, barcoding, populations):
        make()
    print(f'{len(list(OUT.glob("*.csv")))} tables written to {OUT}')
