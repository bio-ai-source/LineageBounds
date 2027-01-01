"""Extract the recordings drawn as lineage trees and embryo maps.

Usage: python -B lineage_trees/build_traces.py MA_ZIP EPIC_ZIP [OUTPUT]
MA_ZIP is the Zenodo archive 4737593, EPIC_ZIP the EPIC bulk archive (see DATA_SOURCES.md).
Writes
  traces.csv.gz         depth-adjusted intensity per cell and frame up to the 450-cell
                        landmark of six protein series
  branch_traces.csv.gz  the same for the ABarpaa sublineage of the SEM-2 and IRX-1 series
  hlh1_embryo.csv       nuclear positions of the RW10112 promoter embryo at its 100- and
                        300-cell landmarks
  hlh1_branches.csv.gz  local reporter intensity per cell and frame in the C and D
                        lineages of the same embryo, up to the 300-cell landmark
"""
from pathlib import Path
import hashlib, sys, zipfile
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SERIES = ['PAL-1_RW10993.csv', 'HLH-2_SYS1049.csv', 'ZTF-6_SYS464.csv', 'EGL-18_SYS673.csv', 'ALR-1_RW10757.csv', 'ALR-1_SYS139.csv']
SISTERS = ['SEM-2_SYS115.csv', 'SEM-2_SYS227.csv', 'IRX-1_SYS84.csv']
PARENT = 'ABarpaa'
SHA = ['9f7f9ffbf99fafecfcc43c4fc1a097ffede75b255ef7d838eb02e320cfc746af',
       '52015788daf133b320efb17b360aa93c988bfbd12b8d27ce3657cf989ca2d163']
EMBRYO = 'CD20070313_rw10026_hlh1_8.csv'


def series(z, name, marks):
    d = pd.read_csv(z.open(name))
    d.columns = ['strain', 'frame', 'cell', 'raw', 'adj']
    last = marks[(marks.file == name) & (marks.side == 'y')].frame.item()
    d = d[d.frame <= last]
    return pd.DataFrame(dict(file=name, frame=d.frame, cell=d.cell, adj=d.adj.round(2)))


if __name__ == '__main__':
    for path, sha in zip(sys.argv[1:3], SHA):
        with open(path, 'rb') as f:
            assert hashlib.file_digest(f, 'sha256').hexdigest() == sha, path
    out = Path(sys.argv[3]) if len(sys.argv) > 3 else HERE
    out.mkdir(parents=True, exist_ok=True)
    marks = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz', usecols=['file', 'side', 'frame']).drop_duplicates()
    with zipfile.ZipFile(sys.argv[1]) as z:
        rows = [series(z, f, marks) for f in SERIES]
        near = [series(z, f, marks) for f in SISTERS]
    pd.concat(rows).to_csv(out/'traces.csv.gz', index=False)
    near = pd.concat(near)
    near = near[near.cell.str.startswith(PARENT)]
    near.to_csv(out/'branch_traces.csv.gz', index=False)
    cells = pd.read_csv(ROOT/'epic/HLH1_cells.csv')
    cells = cells[(cells.file == EMBRYO) & (cells.level == 300)]
    with zipfile.ZipFile(sys.argv[2]) as z:
        name = [n for n in z.namelist() if n.endswith(EMBRYO)][0]
        p = pd.read_csv(z.open(name))
    emb = cells.merge(p[['cell', 'time', 'x', 'y', 'z', 'size']], left_on=['cell', 'frame'], right_on=['cell', 'time'],
                      suffixes=('_start', ''), validate='1:1')
    assert len(emb) == len(cells) == 406
    emb = emb.rename(columns={'x_start': 'founder_positive'})
    emb[['side', 'cell', 'founder', 'frame', 'positive', 'founder_positive', 'linked_gain', 'x', 'y', 'z', 'size']].to_csv(out/'hlh1_embryo.csv', index=False)
    last = cells[cells.side == 'y'].frame.iloc[0]
    b = p[p.cell.str.match('^[CD]') & (p.time <= last)]
    b = pd.DataFrame(dict(file=EMBRYO, frame=b.time, cell=b.cell, local=b.local))
    assert not b.duplicated(['frame', 'cell']).any()
    b.to_csv(out/'hlh1_branches.csv.gz', index=False)
    print('Series', len(SERIES), 'rows', sum(map(len, rows)), 'sister rows', len(near), 'embryo cells', len(emb), 'C and D rows', len(b))
