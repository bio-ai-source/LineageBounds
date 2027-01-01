"""Write figure source data and supporting analyses to Source_Data.xlsx.

python figures/source_data.py [OUTPUT.xlsx]
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from openpyxl.styles import Font, PatternFill, Alignment

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hlh1_signal import EMBRYO, traces_with_calls
ROOT = Path(__file__).resolve().parents[1]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT/'Source_Data.xlsx'


def read(name, **k):
    return pd.read_csv(ROOT/name, **k)


def tree(file):
    """Calls at the 450-cell landmark and the state of the founder of every cell."""
    m = read('atlas/inputs/reporter_landmarks.csv.gz')
    m = m[m.file == file]
    x = m[m.side == 'x'].set_index('cell').adjusted
    y = m[m.side == 'y'].copy()
    y['founder_call'] = y.founder.map(x)
    y['gain'] = ((y.adjusted == 1) & (y.founder_call == 0)).astype(int)
    return y[['cell', 'founder', 'founder_call', 'adjusted', 'gain']].rename(columns={'adjusted': 'endpoint_call'})


def families(file):
    d = read('atlas/results/family_map.csv')
    d = d[(d.file == file) & (d.positive > 0)].sort_values(['positive', 'size'], ascending=False)
    return d[['founder', 'branch', 'call', 'size', 'positive', 'negative']].rename(columns={'call': 'founder_call'})


def sheets():
    emb = read('lineage_trees/hlh1_embryo.csv')
    traces = read('lineage_trees/traces.csv.gz')
    yield 'Fig1A', 'EPIC recording and reporter allele for the RW10112 promoter fusion', read('epic/epic_metadata.csv').query('file==@EMBRYO')
    yield 'Fig1B', 'Nuclear positions and calls of the hlh-1 promoter embryo RW10112 (x, 100-cell landmark; y, 300-cell landmark)', emb
    yield 'Fig1B_signal', 'Reporter signal of every cell of the same embryo at both landmarks', read('epic/HLH1_cells.csv').query('file=="CD20070313_rw10026_hlh1_8.csv" and level==300')
    y = emb[emb.side == 'y'].groupby('founder').agg(size=('cell', 'size'), positive=('positive', 'sum')).reset_index()
    y = y.sort_values(['positive','size'],ascending=False).reset_index(drop=True)
    y['occupied_rank'] = (y.index.to_series()+1).where(y.positive>0)
    y['size_rank'] = y['size'].rank(ascending=False, method='first')
    y['minimum_assignment_gains'] = y.positive.where(y.occupied_rank > emb.query("side=='x'").positive.sum(), 0)
    assert y.minimum_assignment_gains.sum()==9 and y['size'][y.size_rank<=16].sum()==64
    yield 'Fig1D', 'Sizes and positive counts. One minimizing assignment is shown, with arbitrary ordering of ties', y
    yield 'Fig1E', 'Raw intensity and trailing nine-frame ancestral median in C and D. The plotted ratio is local9 / threshold', traces_with_calls()
    yield 'Fig1F', 'RNA, promoter and protein states of the muscle and epidermal modules in the C lineage', read('molecular1/cascade_summary.csv')
    yield 'Fig1F_cells', 'Calls at every C founder and endpoint in the three kinds of record', read('molecular1/cascade_cells.csv')
    yield 'Fig1F_reporters', 'C-lineage positions and call definitions for the hlh-1 promoter and HLH-1 protein recordings', read('molecular1/cells.csv')
    yield 'Fig1F_branches', 'C-lineage endpoints by branch and recording', read('molecular1/branches.csv')
    yield 'Fig1F_rules', 'Reporter thresholds and C-lineage counts', read('molecular1/sensitivity.csv')
    j = read('partial/joint_designs.csv')
    yield 'Fig2A', 'PAL-1 calls (intensities of all frames: lineage_trees/traces.csv.gz)', tree('PAL-1_RW10993.csv')
    yield 'Fig2A_frames', 'Depth-adjusted PAL-1 intensities by frame', traces[traces.file == 'PAL-1_RW10993.csv']
    yield 'Fig2B', 'PAL-1 families with positive cells', families('PAL-1_RW10993.csv')
    yield 'Fig2C', 'HLH-2 families with positive cells', families('HLH-2_SYS1049.csv')
    yield 'Fig2D', 'Share of linked gains certified by each record', read('transcriptome/results/ladder.csv')
    yield 'Fig2E', 'Certified (L1) and linked families with gains', read('transcriptome/results/reporters.csv')[['panel', 'file', 'L1', 'families']]
    yield 'Fig2G', 'Day-6 cells certified to lie in clones without this type at day 2, for every number R of positive clones', read('barcoding/results/curves.csv')
    yield 'Fig2G_allowance,S4C', 'Observed shares of clones with each type at day 2, minima at three times this share, and evidence for concentration', read('barcoding/results/summary.csv')
    yield 'Fig2H', 'The same minima within each starting population', read('barcoding/results/populations.csv')
    yield 'Fig3A', 'States of 16 genes in 94 founder families', read('transcriptome/results/activation.csv')
    yield 'Fig3B', 'All 7,220 genes in disjoint panels, 10 nested partitions', read('shared/panels.csv')
    yield 'Fig3B_rules', 'Shared assignments under six RNA definitions', read('shared/summary.csv')
    yield 'Fig3B_unique', '200 subsamples with one position per annotation', read('shared/unique.csv')
    yield 'Fig3B_reuse', 'Contribution of the distinct-founder constraint', read('shared/relaxation.csv')
    yield 'S3_pair', 'Note S3. Separate and joint RNA gain minima for pal-1 and hlh-1 under six expression rules', read('shared/pal_hlh.csv')
    yield 'S3_families', 'Note S3. Founder calls and family counts for pal-1 and hlh-1 in reference order', read('shared/pal_hlh_families.csv')
    yield 'Fig3C', 'Linked gains, single-gene minimum and gains under the shared assignment for 7,220 genes', read('shared/genes.csv')
    yield 'Fig3C_agreement', 'Agreement with the linked counts for the released order and 20 reordered copies', read('shared/gene_summary.csv')
    g = read('transcriptome/results/processes.csv')
    yield 'Fig3D,S2B', 'Tested biological processes (primary rule) and processes with a false discovery rate below 0.05 (other rules)', g
    yield 'Fig3E', 'Ephrin and Eph receptor RNA: founders, occupied families, minima and joint calls at 360 endpoints', read('transcriptome/results/ephrin.csv')
    f = read('comparison/results/frontiers.csv').query('file=="HLH-2_SYS1049.csv" and view=="adjusted"')
    yield 'Fig4A', 'Fewest HLH-2 gains at each number of mixed families from negative founders', f[['mixed', 'minimum']]
    q = read('organization/profiles.csv').query('scheme=="matched" and metric=="linked_mixed"')
    evidence = read('organization/concentration.csv').query('information=="anonymous" and weight==2')
    ref = read('comparison/results/protein.csv').query('view=="adjusted" and frame=="all"')
    yield 'Fig4A_reference', 'HLH-2 linked point and separate minima for mixed families and gains', ref[ref.file=='HLH-2_SYS1049.csv'][['file','linked_mixed','T','mixed','at_min_gain','at_min_mixed','G']]
    yield 'Fig4B', 'Linked and expected mixed families, detection with hidden founder states', q[['panel', 'file', 'gene', 'observed', 'exact_mean', 'mean', 'q025', 'q975']].merge(evidence[['panel', 'file', 'passes', 'evidence']], on=['panel', 'file'], validate='1:1')
    yield 'Fig4C,S4B', 'Profiles above the threshold of 3,200', read('organization/concentration_summary.csv')
    al = read('organization/alr1_families.csv').query('call_RW10757==0 and call_SYS139==0 and size_RW10757>0 and size_SYS139>0')
    yield 'Fig4D', 'ALR-1 in 92 shared families', al
    yield 'Fig4D_test', 'Cross-strain overlap matched on branch and both family sizes', read('organization/recurrence.csv')
    yield 'Fig4D_RNA', 'alr-1 RNA at the shared founder positions with an RNA annotation, six rules', read('organization/alr1_rna.csv')
    high = al.query('fraction_RW10757>0.5 and fraction_SYS139>0.5')
    for strain in ['RW10757', 'SYS139']:
        f = 'ALR-1_'+strain+'.csv'
        yield 'Fig4E,F_'+strain, 'ALR-1 endpoint calls in '+strain, tree(f)
        yield 'Fig4E_traces_'+strain, 'ALR-1 fluorescence in the six shared families in '+strain, traces[(traces.file == f) & traces.cell.str.startswith(tuple(high.founder))]
    for m in ['ABplaapapa','ABpraapapa']:
        assert m[:-2] in set(high.founder)
    mothers = pd.concat([tree('ALR-1_'+strain+'.csv').assign(strain=strain) for strain in ['RW10757','SYS139']])
    mothers = mothers[mothers.cell.isin(['ABplaapapa','ABpraapapa'])].copy()
    assert len(mothers)==4 and mothers.gain.sum()==3
    mothers['canonical_daughters'] = mothers.cell.map({'ABplaapapa':'AWAL, ASGL','ABpraapapa':'AWAR, ASGR'})
    yield 'Fig4F', 'ALR-1 calls in the two mothers at the later landmark and annotated daughter identities', mothers
    yield 'Fig4G', 'alr-1 RNA in the recurrent and the other shared families (Fisher exact tests)', read('organization/alr1_rna_summary.csv')
    yield 'Fig5A', 'Positive and gained positions at shared landmarks', read('molecular/common.csv')
    yield 'Fig5A_positions', 'Case-sensitive RNA (lowercase) and protein (uppercase) calls at shared positions', read('molecular/common_cells.csv').rename(columns={k: 'RNA_'+k for k in ['ztf-6', 'hlh-2', 'egl-18']})
    yield 'Fig5B', 'Branch-specific marker counts including MS in the HLH-2 series', read('molecular/branches.csv')
    yield 'Fig5C', 'RNA-associated gains from separate margins, paired calls and restored links', read('molecular/summary.csv')
    yield 'Fig5C_profiles', 'Primary results in all 96 profiles', read('molecular/profiles.csv')
    u = read('molecular/sisters.csv')
    m = read('atlas/results/rna_mapping.csv').set_index('label')
    for k in ['gain', 'other']:
        u['cells_'+k] = u['annotation_'+k].map(m.cells)
        u['detected_'+k] = (u['rate_'+k]*u['cells_'+k]).round().astype(int)
    yield 'Fig5D', 'Sister founders including ABarpaaa and ABarpaap, with denominators for RNA detection', u
    yield 'Fig5D_traces', 'Depth-adjusted reporter intensity by frame in the ABarpaa sublineage (SEM-2, IRX-1)', read('lineage_trees/branch_traces.csv.gz')
    sis = pd.concat([tree(f).assign(file=f) for f in ['SEM-2_SYS115.csv','SEM-2_SYS227.csv','IRX-1_SYS84.csv']])
    yield 'Fig5D_calls', 'Lifetime calls for the two sister lineages in each reporter recording', sis[sis.founder.isin(['ABarpaaa','ABarpaap'])]
    yield 'Fig5E', 'Gene-balanced concordance and sensitivity analyses', read('molecular/sister_summary.csv')
    yield 'Fig5E_genes', 'Concordance per gene and matched comparison', read('molecular/sister_genes.csv')
    yield 'Fig5F', 'Onset of protein gains by founder RNA: pooled and gene-averaged, six rules, two panels', read('molecular/timing.csv')
    yield 'Fig5F_genes', 'Mean number of divisions to onset per gene (primary rule)', read('molecular/timing_genes.csv')
    yield 'Fig5F_families', 'Every gaining family: divisions to onset and founder RNA (primary rule)', read('molecular/timing_families.csv')
    yield 'NoteS5_tissue', 'Tissue contrast in 265 genes', read('atlas/results/tissue_genes.csv')
    yield 'NoteS5_founders', 'Founder RNA in gaining and other families', read('atlas/results/founder_rna.csv')
    yield 'NoteS5_soma', 'RNA contrasts for the 28 strata excluding the germ line', read('tissue_checks/somatic_genes.csv')
    d = read('atlas/results/family_map.csv').query('file=="HLH-2_SYS1049.csv"')
    yield 'Fig6A', 'Grouped mixed HLH-2 families', d[(d.positive > 0) & (d.negative > 0)][['size', 'positive', 'negative']].sort_values(['positive', 'size'], ascending=False)
    yield 'Fig6B,C', 'Required related pairs and error-free budgets at 45 gains (-1, no number suffices)', read('partial/hlh2_limits.csv')
    yield 'Fig6D,S6C', 'Exact power of labels for the partial HLH-2 record', j
    yield 'Fig6D_pairs', 'Power of the calibrated test of sampled pairs', read('partial/pair_design.csv')
    yield 'Fig6E', 'Expected detections among 70 eligible profiles (41 exceeding 5% gains)', read('atlas/results/design_budgets.csv')
    k = read('atlas/results/design_case_curves.csv')
    yield 'Fig6F', 'Power for LAG-1 and HLH-2', k[k['view'] == 'adjusted'][['gene', 'k', 'power', 'combined_power']]
    cases = read('atlas/results/design_cases.csv').query('view=="adjusted"')
    yield 'Fig6F_design', 'First and sustained 80% power and error-free budget for the recorded composition', cases[['file','gene','combined_first80','combined_stable80']].merge(ref[['file','spec0']],on='file',validate='1:1')
    v = read('atlas/results/definitions.csv')
    yield 'FigS1A', 'Minima of every protein profile under eight definitions', v[['file', 'gene', 'view', 'R', 'B', 'A', 'H', 'G', 'T', 'unclassified_start', 'unclassified_end']]
    yield 'FigS1B', 'Promoter panel under alternative definitions', read('epic/epic_summary.csv').query('cohort=="nonzero_R" and level==300')[['view', 'series', 'H', 'G', 'T']]
    yield 'FigS2A', 'Transcript gains under six expression rules', read('transcriptome/results/summary.csv')
    yield 'FigS2C', 'Certified share after subsampling endpoints', read('transcriptome/results/capture.csv')
    yield 'FigS3A-D', 'Certified minima and estimates for 7,220 genes', read('estimators/results/genes.csv')
    yield 'FigS3E,F', 'Point estimates compared with the certified minimum and the linked number', read('estimators/results/scores.csv')
    yield 'FigS4A', 'Redistribution of positive calls', read('organization/totals.csv').query('metric=="linked_mixed"')
    yield 'NoteS4_null', 'Concentration test on uniformly redistributed calls (200 data sets per profile)', read('calibration/results/concentration_null.csv').query('coherence==0')
    yield 'FigS5A,B', 'RNA in matched batch and age strata', read('tissue_checks/strata.csv').query('comparator=="somatic" and minutes==60')
    t = read('tissue_checks/cell_types.csv')
    t['log2_ratio'] = np.log2((t.other_cpm+1)/(t.int_cpm+1))
    yield 'FigS5C', 'RNA in 33 somatic cell types and in the intestine', t[t.gene.isin(['ZTF-6', 'HLH-2', 'EGL-18'])]
    yield 'FigS5D', 'AUC of the cognate transcript', read('atlas/results/rna_genes.csv').query('mode=="main"').sort_values('auc')
    w = read('comparison/results/protein.csv').query('view=="adjusted" and frame=="all" and R>0')
    yield 'FigS6A', 'Gains certified by pairs', w[['file', 'gene', 'H', 'pair', 'joint', 'G']]
    b = read('atlas/results/design_profiles50.csv').merge(read('comparison/results/protein.csv').query('view=="adjusted" and frame=="all"')[['file', 'spec0']], on='file')
    yield 'FigS6B', 'Error-free budgets for the recorded composition (spec0; -1, no number suffices)', b[['file', 'gene', 'R', 'B', 'K', 'T', 'spec0']]
    n = read('systems/cells.csv.gz').query('study=="ES cells" and arm=="RA"')
    low = n[(n.side == 'y') & (n.value == 0)].groupby(['field', 'founder']).size().rename('NANOG_low_endpoints').reset_index()
    low['rank'] = low.groupby('field').NANOG_low_endpoints.rank(method='first',ascending=False).astype(int)
    low['free_founders'] = low.field.map(n[(n.side=='x') & (n.value!=1)].groupby('field').size())
    yield 'FigS7A,B', 'NANOG-low endpoint counts after retinoic acid, with interchangeable ranks for ties', low.sort_values(['field','rank'])
    yield 'FigS7C', 'State changes in mammalian cells, combined over fields', read('systems/results/summary.csv')
    yield 'FigS7_fields', 'Changes and family counts in each experiment and condition', read('systems/results/fields.csv')
    for key in ['Table_1'] + [f'Supplemental_Table_S{i}' for i in range(1,13)]:
        yield key.replace('Supplemental_Table_', 'Table').replace('Table_1','Table1'), key.replace('_',' ')+' source values', read('tables/output/'+key+'.csv')


if __name__ == '__main__':
    with pd.ExcelWriter(OUT, engine='openpyxl') as w:
        items = [(name.replace(',', '_'), title, d) for name, title, d in sheets()]
        pd.DataFrame([(n, t, len(d)) for n, t, d in items], columns=['Sheet', 'Content', 'Rows']).to_excel(w, sheet_name='Contents', index=False)
        for n, _, d in items:
            assert len(d) and len(n) <= 31, n
            d.to_excel(w, sheet_name=n, index=False)
        for s in w.book.worksheets:
            s.freeze_panes = 'A2'
            s.sheet_view.showGridLines = False
            s.auto_filter.ref = s.dimensions
            s.sheet_properties.pageSetUpPr.fitToPage = True
            s.sheet_properties.tabColor = '006C66' if 'Fig' in s.title else '173758'
            s.row_dimensions[1].height = 23
            for c in s[1]:
                c.fill = PatternFill('solid', fgColor='E5EBEF')
                c.font = Font(bold=True,color='000000')
                c.alignment=Alignment(vertical='center')
                s.column_dimensions[c.column_letter].width = max(15,min(54,max(len(str(s.cell(row=i,column=c.column).value)) for i in range(1,min(s.max_row,48)+1))+3))
        w.book['Contents'].column_dimensions['A'].width = 26
        w.book['Contents'].column_dimensions['B'].width = 110
        for i in range(2,len(items)+2):
            c=w.book['Contents'].cell(i,1)
            c.hyperlink = "#'"+c.value+"'!A1"
            c.font=Font(color='000000',underline='single')
            w.book['Contents'].row_dimensions[i].height=31
            w.book['Contents'].cell(i,2).alignment=Alignment(vertical='center',wrap_text=True)
    print(f'{len(items)} data sheets written to {OUT}')
