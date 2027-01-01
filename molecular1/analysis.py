"""Compare hlh-1 reporter gains by named branch across all C-lineage recordings.

Run from the analysis package with python -B molecular1/analysis.py.
The four C granddaughters define the comparison (Sulston et al., 1983):
Cap and Cpp are the body wall muscle branches, Caa and Cpa are the other
branches. The lineage prefix aligns homologous branches across embryos;
founder states always come from each embryo's own 100-cell landmark.
Each recording retains its own endpoint and reporter definition.
"""
from pathlib import Path
import sys
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'epic'))
from epic import DEFS

SUBBRANCHES = ('Caaa','Caap','Capa','Capp','Cpaa','Cpap','Cppa','Cppp')
PROTEIN_RULES = ('adjusted','raw','low','high','three','halves','now','trail')


def insert_calls(rows, data, assay, rule, primary, calls, strain, level, cutoff=None):
    """Record the signed calls before summarizing gains. Binary for these cells."""
    z = data[['file','side','cell','founder','frame']].copy()
    z['call'] = calls.astype(int)
    z = z[z.cell.str.startswith('C')].copy()
    assert z.call.isin([0,1]).all()
    assert not z.duplicated(['side', 'cell']).any()
    z['assay'], z['strain'], z['level'] = assay, strain, level
    z['rule'], z['primary'], z['cutoff'] = rule, int(primary), float('nan') if cutoff is None else float(cutoff)
    z['branch'] = z.cell.str[:4]
    z['ancestor'] = z.cell.str[:3]
    z['muscle_branch'] = z.ancestor.isin(['Cap','Cpp']).astype(int)
    assert (z.branch == z.founder.str[:4]).all()
    assert set(z.branch) == set(SUBBRANCHES)
    x = z[z.side == 'x'].set_index('cell')['call']
    z['founder_call'] = z.founder.map(x)
    assert z.founder_call.notna().all()
    z['gain'] = ((z.side=='y') & (z.call==1) & (z.founder_call==0)).astype(int)
    rows.append(z)


def main():
    df = pd.read_csv(ROOT/'epic/HLH1_cells.csv')
    df = df[df.level==300]
    assert df.file.nunique() == 3
    pt = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz')
    pt = pt[pt.file.str.startswith('HLH-1_')]
    assert set(pt.file) == {'HLH-1_RW10481.csv'}
    rows = []
    for file, d in df.groupby('file',sort=True):
        for rule, (col, base, fraction) in DEFS.items():
            # Compute cutoffs on all cells at both landmarks, before the C restriction.
            cut = max(base, fraction*d[col].max())
            calls = d[col] > cut
            if rule == 'primary':
                assert (calls == d.positive).all()
            insert_calls(rows, d, 'promoter', rule, rule=='primary', calls,
                         d.strain.iloc[0], 300, cut)
    for rule in PROTEIN_RULES:
        insert_calls(rows, pt, 'protein', rule, rule=='adjusted', pt[rule],
                     'RW10481', 450)
    cells = pd.concat(rows, ignore_index=True)
    key = ['file','strain','assay','level','rule','primary']
    cols = key+['ancestor','branch','muscle_branch','side','frame','cell',
                'founder','founder_call','call','gain','cutoff']
    cells = cells[cols].sort_values(['file','rule','side','cell']).reset_index(drop=True)
    x = cells[cells.side=='x']
    y = cells[cells.side=='y']
    branches = y[y.primary==1].groupby(key+['ancestor','branch','muscle_branch']).agg(
        endpoints=('cell','size'), positive=('call','sum'), gains=('gain','sum'),
        founders=('founder','nunique'), cells=('cell',' '.join)).reset_index()
    assert (branches.positive == branches.gains).all()
    assert len(branches)==32
    summary = x.groupby(key).agg(founders=('cell','size'),positive_founders=('call','sum'))
    for i, label in [(1,'Cap_Cpp'),(0,'Caa_Cpa')]:
        s = y[y.muscle_branch==i].groupby(key).agg(
            endpoints=('cell','size'), positive=('call','sum'), gains=('gain','sum'))
        summary = summary.join(s.add_prefix(label+'_'))
    summary = summary.reset_index()
    main_calls = summary[summary.primary==1]
    assert list(main_calls.Cap_Cpp_gains)==[8,8,8,16]
    assert list(main_calls.Caa_Cpa_endpoints)==[14,12,13,15]
    assert main_calls.Caa_Cpa_positive.eq(0).all()
    assert summary.positive_founders.eq(0).all()
    assert (summary.Cap_Cpp_gains==summary.Cap_Cpp_endpoints).all()
    assert (summary.loc[summary.rule!='fixed','Caa_Cpa_positive']==0).all()
    assert list(summary.loc[summary.rule=='fixed','Caa_Cpa_positive'])==[0,1,2]
    promoters = y[(y.assay=='promoter') & (y.primary==1) & (y.gain==1)]
    assert promoters.groupby('file').cell.apply(lambda s: tuple(sorted(s))).nunique()==1
    cells.to_csv(HERE/'cells.csv',index=False)
    branches.to_csv(HERE/'branches.csv',index=False)
    summary.to_csv(HERE/'sensitivity.csv',index=False)
    print(main_calls.to_string(index=False))


if __name__=='__main__':
    main()
