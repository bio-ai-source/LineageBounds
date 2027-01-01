"""Repeated endpoint definitions for illustrative profiles, preserving primary panel membership."""
import sys
import argparse
import pandas as pd
import numpy as np
from organize import HERE,BASE,domain
from robust import profile
sys.path.insert(0,str(BASE/'epic'))
from epic import DEFS

def estimate(d,x,y):
    base=d[d.side=='x'].copy()
    end=d[d.side=='y'].copy()
    ix=pd.Index(base.cell).get_indexer(end.founder)
    assert min(ix)>=0
    base['branch']=base.cell.map(domain)
    base['call']=x
    base['size']=np.bincount(ix,minlength=len(x))
    base['positive']=np.bincount(ix[y==1],minlength=len(x))
    base['negative']=np.bincount(ix[y==0],minlength=len(x))
    g,e=profile(base)['anonymous']
    return dict(R=sum(x!=0),positives=sum(y==1),deficit=float(g),evidence=float(e),passes=int(e>=3200))

def main(write):
    checks=pd.read_csv(HERE/'concentration.csv').query("information=='anonymous' and weight==2")
    chosen=checks[checks.passes==1]
    rows=[]
    for panel,d in [('protein',pd.read_csv(BASE/'atlas/inputs/reporter_landmarks.csv.gz')),('promoter',pd.read_csv(BASE/'epic/epic_landmarks.csv.gz').query('level==300'))]:
        for it in chosen[chosen.panel==panel].itertuples():
            block=d[d.file==it.file]
            views=d.columns[5:] if panel=='protein' else list(DEFS)
            for v in views:
                if panel=='promoter':
                    sig,base,rate=DEFS[v]
                    calls=(block[sig]>max(base,rate*block[sig].max())).astype(int)
                else:calls=block[v]
                est=estimate(block,calls[block.side=='x'].to_numpy(),calls[block.side=='y'].to_numpy())
                if v in ['adjusted','primary']:
                    assert np.isclose(est['deficit'],it.deficit) and np.isclose(est['evidence'],it.evidence)
                rows.append(dict(panel=panel,file=it.file,gene=it.gene,strain=it.strain,view=v,**est))
    frame=pd.DataFrame(rows)
    print(frame.groupby(['panel','file']).agg(positive=('deficit',lambda x:sum(x>0)),min_R=('R','min'),passes=('passes','sum'),views=('passes','count')).to_string())
    path=HERE/'sensitivity.csv'
    if write:frame.to_csv(path,index=False,float_format='%.13g')
    else:pd.testing.assert_frame_equal(pd.read_csv(path),frame,rtol=1e-10,atol=1e-10,check_dtype=False)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
