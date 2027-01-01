"""Sensitivity to calls below ABarapa in the SYS1049 protein profile."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from joint import describe
from summary import compare
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'atlas'))
from profiles import split

def calculate():
    data=pd.read_csv(base.parent/'atlas/inputs/reporter_landmarks.csv.gz')
    g=data[data.file=='HLH-2_SYS1049.csv']
    x,y,p=split(g)
    ix=x.index.str.startswith('ABarapa')
    iy=y.index.str.startswith('ABarapa')
    assert np.array_equal(ix[p],iy) and ix.sum()==2 and iy.sum()==11
    names=g[g.cell.str.startswith('ABarapa')].copy()
    counts=[]
    for view in data.columns[5:]:
        for test in ['recorded','mask_descendants','mask_both']:
            a=x[view].to_numpy(copy=True);z=y[view].to_numpy(copy=True)
            if test!='recorded':z[iy]=-1
            if test=='mask_both':a[ix]=-1
            s=np.bincount(p,minlength=len(a));t=np.bincount(p[z==1],minlength=len(a))
            neg=np.bincount(p[z==0],minlength=len(a))
            r=int((a!=0).sum())
            mixed,_=describe(s,t,neg,a)
            vals=compare(s,t,r,len(z)//20)
            counts.append(dict(view=view,condition=test,ABarapa_called=int(sum(z[iy]==1)),
                ABarapa_unresolved=int(sum(z[iy]<0)),T=int(t[a==0].sum()),**mixed,**vals))
    return names,pd.DataFrame(counts)

if __name__=='__main__':
    out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'results'
    out.mkdir(exist_ok=True,parents=True)
    names,b=calculate()
    names.to_csv(out/'ABarapa_names.csv',index=False)
    b.to_csv(out/'ABarapa.csv',index=False)
    print(b[['view','condition','ABarapa_called','G','mixed','at_min_gain','at_min_mixed','T']].to_string(index=False))
