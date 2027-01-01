"""Frame-by-frame reconstruction of the promoter signal used for Fig. 1B,E."""
from pathlib import Path
from statistics import median
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
EMBRYO = 'CD20070313_rw10026_hlh1_8.csv'


def traces_with_calls():
    """Use the last nine observations on the ancestral path as in EPIC landmark calls."""
    d = pd.read_csv(ROOT/'lineage_trees/hlh1_branches.csv.gz')
    marks = pd.read_csv(ROOT/'epic/HLH1_cells.csv').query('file==@EMBRYO and level==300')
    threshold = marks.cut.unique().item()
    raw = d.set_index(['frame','cell']).local.to_dict()
    def signal(f, c):
        z = []
        for t in range(f, f-9, -1):
            if (t,c) not in raw:
                c = c[:-1]
            if (t,c) not in raw:
                return float('nan')  # Earlier parent not part of C or D.
            z.append(raw[t,c])
        return median(z)
    d['local9'] = [signal(r.frame, r.cell) for r in d.itertuples()]
    d['threshold'] = threshold
    d['ratio'] = d.local9 / threshold
    d['displayed'] = (d.frame >= 50) & d.cell.str.startswith(('Caa','Cap','Cpa','Cpp','Da','Dp'))
    assert d.loc[d.displayed, 'local9'].notna().all()
    cd = marks[marks.cell.str.startswith(('C','D'))]
    m = cd.merge(d[['cell','frame','local9']], on=['cell','frame'], how='left',
                 validate='1:1', suffixes=('_record','_tree'))
    assert (m.local9_tree == m.local9_record).all()
    assert ((m.local9_tree > threshold) == m.positive).all()
    return d
