"""Muscle and epidermal regulators on the C lineage in RNA, promoter and protein records.

Run from the analysis package with python -B molecular1/cascade.py, after
molecular1/analysis.py and atlas/rna.py.

PAL-1 activates two sets of transcription factors in the C lineage (Yanai et al. 2008,
doi:10.1038/msb.2008.6): the muscle module (HLH-1, UNC-120, HND-1) in the Cap and Cpp
branches and the epidermal module (ELT-1, ELT-3, LIN-26, NHR-25) in the Caa and Cpa
branches. This program lists, for every C founder at the 100-cell landmark and every
C endpoint, the calls of these genes in three independent records:

  RNA       lineage-mapped transcriptome (GSE126954), primary rule of the article
  promoter  three hlh-1 promoter recordings (EPIC), primary rule
  protein   one reporter series per transcription factor (first series by file name)

cascade_cells.csv    one row per layer, gene, landmark and cell
cascade_summary.csv  founders and endpoints by branch group for every layer and gene
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'transcriptome'))
from transcriptome import Atlas

MODULE = {'PAL-1': 'upstream', 'HND-1': 'muscle', 'HLH-1': 'muscle', 'UNC-120': 'muscle',
          'ELT-1': 'epidermal', 'ELT-3': 'epidermal', 'LIN-26': 'epidermal', 'NHR-25': 'epidermal'}
# Transcripts of the regulators and of one structural gene per tissue.
RNA = {'pal-1': 'upstream', 'hnd-1': 'muscle', 'hlh-1': 'muscle', 'unc-120': 'muscle', 'myo-3': 'muscle',
       'elt-1': 'epidermal', 'nhr-25': 'epidermal', 'lin-26': 'epidermal', 'elt-3': 'epidermal', 'dpy-7': 'epidermal'}
MUSCLE = ('Cap', 'Cpp')


def frame(layer, gene, module, source, side, cell, founder, call, value=np.nan):
    return pd.DataFrame(dict(layer=layer, gene=gene, module=module, source=source, side=side, cell=cell,
                             founder=founder, call=call, value=value))


def main():
    rows = []
    # Protein reporters.
    lm = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz', usecols=['file', 'side', 'cell', 'founder', 'adjusted'])
    lm = lm[lm.cell.str.startswith('C')]
    for gene, module in MODULE.items():
        files = sorted(f for f in lm.file.unique() if f.split('_')[0] == gene)
        q = lm[lm.file == files[0]]
        rows.append(frame('protein', gene, module, files[0][:-4], q.side, q.cell, q.founder, q.adjusted))
    # hlh-1 promoter recordings.
    pr = pd.read_csv(HERE/'cells.csv').query('assay=="promoter" and primary==1')
    for f, q in pr.groupby('file', sort=True):
        rows.append(frame('promoter', 'hlh-1', 'muscle', f[:-4], q.side, q.cell, q.founder, q.call))
    # Lineage-mapped RNA at the reference positions.
    a = Atlas()
    X, Y = a.calls()
    row = {g: i for i, g in enumerate(a.gene)}
    x, y = a.x, a.y.iloc[a.read]
    kx, ky = x.cell.str.startswith('C').to_numpy(), y.cell.str.startswith('C').to_numpy()
    for gene, module in RNA.items():
        i = row[gene]
        for side, d, k, calls in [('x', x, kx, X[i]), ('y', y, ky, Y[i])]:
            j = [a.index[v] for v in d.annotation[k]]
            rows.append(frame('RNA', gene, module, 'GSE126954', side, d.cell[k].to_numpy(), d.founder[k].to_numpy(),
                              calls[k].astype(int), 1e6*a.umi[i, j]/a.depth[j]))
    d = pd.concat(rows, ignore_index=True)
    d['branch'] = d.cell.str[:4]
    d['group'] = np.where(d.cell.str[:3].isin(MUSCLE), 'muscle', 'epidermal')
    assert (d.branch == d.founder.str[:4]).all() and d.call.isin([0, 1]).all()
    start = d[d.side == 'x'].set_index(['layer', 'gene', 'source', 'cell']).call
    d['founder_call'] = [start.get(k, np.nan) for k in zip(d.layer, d.gene, d.source, d.founder)]
    assert d.founder_call.notna().all()
    d['gain'] = ((d.side == 'y') & (d.call == 1) & (d.founder_call == 0)).astype(int)
    d = d.sort_values(['layer', 'gene', 'source', 'side', 'cell']).reset_index(drop=True)
    d.to_csv(HERE/'cascade_cells.csv', index=False, float_format='%.6g')

    out = []
    for (layer, gene, module, source), q in d.groupby(['layer', 'gene', 'module', 'source'], sort=False):
        r = dict(layer=layer, gene=gene, module=module, source=source)
        for g in ('muscle', 'epidermal'):
            f, e = q[(q.side == 'x') & (q.group == g)], q[(q.side == 'y') & (q.group == g)]
            r |= {g+'_founders': len(f), g+'_founders_positive': int(f.call.sum()), g+'_endpoints': len(e),
                  g+'_positive': int(e.call.sum()), g+'_gains': int(e.gain.sum())}
        out.append(r)
    s = pd.DataFrame(out)
    s.to_csv(HERE/'cascade_summary.csv', index=False)
    print(s.to_string(index=False))
    def counts(layer, gene, columns):
        return tuple(int(v) for v in s[(s.layer == layer) & (s.gene == gene)].iloc[0][columns])
    # The two modules occupy alternate branches in every record.
    for gene in ('HLH-1', 'UNC-120'):
        assert counts('protein', gene, ['muscle_positive', 'muscle_endpoints', 'epidermal_positive']) == (16, 16, 0)
    for gene in ('ELT-1', 'NHR-25'):
        assert counts('protein', gene, ['epidermal_positive', 'epidermal_endpoints', 'muscle_positive']) == (15, 15, 0)
    assert counts('RNA', 'hlh-1', ['muscle_founders_positive', 'muscle_founders', 'muscle_positive', 'muscle_endpoints', 'epidermal_positive']) == (4, 4, 16, 16, 0)
    assert counts('RNA', 'myo-3', ['muscle_founders_positive', 'muscle_gains', 'epidermal_positive']) == (0, 16, 0)


if __name__ == '__main__':
    main()
