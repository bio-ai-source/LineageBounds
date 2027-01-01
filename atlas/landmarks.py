"""Landmarks, founder links and expression calls of one protein-reporter series."""
import numpy as np
import pandas as pd

CALIBRATION="AHA-1_SYS135.csv"
SPECIAL={"Z2":"P4","Z3":"P4","P4":"P3","D":"P3","P3":"P2","C":"P2","MS":"EMS","E":"EMS"}
MICRO=1000000


def histories(frame):
    """At most six decimal places. All threshold ties are evaluated exactly."""
    t=frame.sort_values(["Cell-name","Time"])
    n=t['Cell-name'].to_numpy(str)
    time=t.Time.to_numpy(int)
    vals=t[["Adjustment-expression","Raw-expression"]].to_numpy(float)*MICRO
    good=np.isfinite(vals)
    if np.any(np.abs(vals[good]-np.rint(vals[good]))>1.e-5):
        raise ArithmeticError("Recheck precision")
    a=np.rint(np.where(good,vals,0)).astype(np.int64)
    names,ix,lens=np.unique(n,return_index=True,return_counts=True)
    first=time[ix]
    last=time[ix+lens-1]
    # Require exactly one record at each integer time.
    fail=np.r_[False,(n[1:]==n[:-1]) & (np.diff(time)!=1)]
    bad=(np.logical_or.reduceat(fail,ix)) | (lens<5)
    ind=np.repeat(np.arange(len(ix)),lens)
    offset=np.arange(len(n))-ix[ind]
    live=(offset>0)&(offset<lens[ind]-1)
    half=live & (offset<=(lens[ind]-2)//2)
    def call(mask,ch=0,cut=3200000):
        val=np.add.reduceat(a[:,ch]*mask,ix)
        m=np.add.reduceat(mask.astype(np.int64),ix)
        unknown=bad|np.logical_or.reduceat(~good[:,ch],ix)|(m==0)
        return np.where(unknown,-1,(val>=m*cut).astype(int))
    x0,x1=call(half),call(live&~half)
    values=dict(adjusted=call(live),raw=call(live,1),low=call(live,cut=2400000),
        high=call(live,cut=4000000),halves=np.where(x0==x1,x0,-1))
    def at(f):
        pos=np.unique(ind[time==f])
        med=call(abs(time-f)<=1)
        med[(first>=f)|(last<=f)]=-1
        order=('adjusted','raw','low','high','three','halves')
        data={k:dict(values,three=med)[k][pos] for k in order}
        return names[pos],data
    return at,dict(zip(names,first)),dict(zip(names,last)),int(fail.sum()),int(bad.sum())


def landmarks(name,t):
    """Calls at the first frames with 100 and 450 named cells under all eight definitions.

    -1 unresolved, 0 negative, 1 positive. Every step from an endpoint to its founder must
    be observed in consecutive frames.
    """
    if t.TF_strain.nunique()!=1 or t.TF_strain.iloc[0]+'.csv'!=name:
        raise ValueError("Unexpected reporter")
    cnt=t.groupby("Time")['Cell-name'].nunique().sort_index()
    f1,f2=[int(cnt.index[cnt>=k][0]) for k in [100,450]]
    at,first,last,_,_=histories(t)
    x,left=at(f1)
    y,right=at(f2)
    start=set(x)
    founder=[]
    for child in y:
        v=child
        while v not in start:
            p=SPECIAL.get(v,v[:-1])
            if p not in last or last[p]+1!=first[v]:
                raise ValueError("Nonconsecutive lineage history")
            v=p
        founder.append(v)
    tables=[]
    for side,f,cells,origin,data in [('x',f1,x,list(x),left),('y',f2,y,founder,right)]:
        d=pd.DataFrame(dict(file=name,side=side,cell=cells,founder=origin,frame=f)).assign(**data)
        a=t[t.Time.between(f-2,f)].pivot(index='Cell-name',columns='Time',values='Adjustment-expression').reindex(cells)
        a=a.reindex(columns=range(f-2,f+1)).replace([np.inf,-np.inf],np.nan)
        # Calls that use no later frame.
        d['now']=np.where(a[f].isna(),-1,(a[f].to_numpy()>=3.2).astype(int))
        d['trail']=np.where(a.isna().any(axis=1),-1,(np.rint(a*1e6).sum(axis=1)>=9600000).astype(int))
        tables.append(d)
    return pd.concat(tables,ignore_index=True)


def onsets(t,d):
    """Where expression starts between the landmarks, for every positive endpoint with a negative founder.

    onset: earliest cell after the founder from which all cells on the path to the endpoint are
    positive under the primary definition. onset_frame: the same if one frame above the threshold
    is enough. founder_frame: 1 if the founder itself reaches the threshold in any frame, although
    its mean does not, so that all gains of its family may share one earlier onset.
    """
    t=t.sort_values(['Cell-name','Time'])
    value=np.rint(t['Adjustment-expression'].to_numpy(float)*MICRO)
    names,ix,lens=np.unique(t['Cell-name'].to_numpy(str),return_index=True,return_counts=True)
    calls={}
    peak={}
    for c,i,k in zip(names,ix,lens):
        peak[c]=int(np.nanmax(value[i:i+k],initial=-np.inf)>=3200000)
        v=value[i+1:i+k-1]
        valid=k>=5 and np.isfinite(value[i:i+k]).all()
        calls[c]=(valid and v.mean()>=3200000,valid and v.max()>=3200000)
    x=d[d.side=='x'].set_index('cell').adjusted
    y=d[(d.side=='y')&(d.adjusted==1)]
    rows=[]
    for c,f in zip(y.cell,y.founder):
        if x[f]:continue
        first=[]
        for rule in (0,1):
            v=c
            while SPECIAL.get(v,v[:-1])!=f and calls[SPECIAL.get(v,v[:-1])][rule]:
                v=SPECIAL.get(v,v[:-1])
            first.append(v)
        rows.append((d.file.iloc[0],c,f,*first,peak[f]))
    return pd.DataFrame(rows,columns=['file','cell','founder','onset','onset_frame','founder_frame'])
