"""Conditional redistribution of resolved endpoint states to retained family slots."""
from pathlib import Path
import argparse
from math import comb
from itertools import groupby
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
RULES = ('profile', 'branch', 'matched')
COLS = ['incompatible', 'extra_mixed', 'extra_gains', 'G','gains','mixed_families','linked_mixed','gains_with_negative','same_family_gain_pairs']
SEED = 6348951
REPS = 4999

def domain(s):
    if s.startswith('AB'): return s[:4]
    if s.startswith('MS'): return 'MS'
    if s[0] in 'CDE': return s[0]
    return 'germline'

def inputs():
    a = pd.read_csv(BASE/'atlas/results/family_map.csv')
    assert a.founder.map(domain).eq(a.branch).all()
    b = pd.read_csv(BASE/'epic/epic_families.csv.gz').query('level==300 and cohort=="promoter"').rename(columns={'x':'call','positives':'positive'})
    b['negative'] = b['size']-b.positive
    b['branch'] = b.founder.map(domain)
    for panel,df in [('protein',a), ('promoter',b)]:
        old = pd.read_csv(BASE/'comparison/results'/(panel+'.csv'))
        if panel=='protein':old=old.query('view=="adjusted" and frame=="all"')
        old=old.set_index('file')
        assert set(old.index)==set(df.file)
        for f,d in df.groupby('file'):
            if int((d.call!=0).sum())>0:
                yield panel,f,d.sort_values('founder'),old.loc[f]

def metrics(y,known,x):
    """Rows of y count definite positives in each family. Require R > 0."""
    r=int((x!=0).sum())
    m=(y>0)&(y<known)
    # Minimize gains, breaking ties in favor of covering mixed families.
    w=np.partition(2*y+m,-r,axis=1)[:,-r:]
    g=y.sum(1)-(w//2).sum(1)
    # Minimize mixed families, breaking ties in favor of covering positives.
    hi=int(known.max())+1
    z=np.partition(y+m*hi,-r,axis=1)[:,-r:]
    j=(z//hi).sum(1)-(w%2).sum(1)
    q=y.sum(1)-(z%hi).sum(1)-g
    assert (j>=0).all() and (q>=0).all() and ((j>0)==(q>0)).all()
    t=y*(x==0)
    return np.column_stack([j>0,j,q,g,t.sum(1),m.sum(1),(m&(x==0)).sum(1),(t*m).sum(1),((t*(t-1))//2).sum(1)])

def strata(d,rule):
    groups={}
    for k,it in enumerate(d.itertuples()):
        key={'profile':(), 'branch':(it.branch,), 'matched':(it.branch,it.call,it.size,it.positive+it.negative)}[rule]
        if it.positive+it.negative>0:
            groups.setdefault(key,[]).append(k)
    return [np.array(v) for v in groups.values()]

def draw(d,x,known,y,rule,rng,n):
    draws=np.tile(y,(n,1))
    expected=np.zeros(4)
    variable=0
    mobile=0
    for ix in strata(d,rule):
        slots=known[ix]
        total,ones=map(int,[sum(slots),sum(y[ix])])
        if len(ix)>1 and 0<ones<total:
            draws[:,ix]=rng.multivariate_hypergeometric(slots,ones,size=n,method='marginals')
            variable+=1
            mobile+=int(y[ix][x[ix]==0].sum())
        assert (draws[:,ix].sum(1)==ones).all()
        for i in ix:
            if x[i]!=0:continue
            a=int(known[i])
            full=comb(ones,a)/comb(total,a)
            empty=comb(total-ones,a)/comb(total,a)
            expected[0]+=a*ones/total
            expected[1]+=1-full-empty
            expected[2]+=a*(ones/total-full)
            expected[3]+=comb(a,2)*comb(ones,2)/comb(total,2) if total>1 else 0
    assert (draws<=known).all() and (draws>=0).all()
    z=metrics(draws,known,x)
    if rule=='matched':assert (z[:,4]==y[x==0].sum()).all()
    return z,expected,variable,mobile

def table(n):
    rows=[]
    sims=[]
    keys={}
    for i,(panel,f,d,old) in enumerate(inputs()):
        x=d.call.to_numpy(dtype=np.int32)
        y=d.positive.to_numpy(dtype=np.int32)
        known=y+d.negative.to_numpy(dtype=np.int32)
        assert (known<=d['size'].to_numpy()).all()
        real=metrics(y[None,:],known,x)[0]
        assert tuple(real[1:5])==(old.at_min_gain-old.mixed,old.at_min_mixed-old.G,old.G,old['T'])
        assert real[6]==old.linked_mixed
        for j,rule in enumerate(RULES):
            rng=np.random.default_rng([SEED,i,j])
            z,e,var,mobile=draw(d,x,known,y,rule,rng,n)
            for a,stat in enumerate(COLS):
                row=dict(panel=panel,file=f,gene=old.gene,scheme=rule,variable_blocks=var,mobile_gains=mobile,metric=stat,observed=real[a],exact_mean=e[[4,6,7,8].index(a)] if a in [4,6,7,8] else np.nan)
                rows.append(row)
                sims.append(z[:,a])
    a=pd.DataFrame(rows)
    t=np.stack(sims,axis=0)
    def enrich(df,X):
        df=df.copy()
        df['replicates']=n
        df['mean']=X.mean(1)
        df['q025'],df['q975']=np.quantile(X,[.025,.975],axis=1,method='inverted_cdf')
        df['at_least']=(X>=df.observed.to_numpy()[:,None]).sum(1)
        df['at_most']=(X<=df.observed.to_numpy()[:,None]).sum(1)
        return df
    summary=[];total=[]
    for (panel,scheme,metric),q in a.groupby(['panel','scheme','metric'],sort=False):
        assert len(q)==dict(protein=96,promoter=64)[panel]
        summary.append(dict(panel=panel,scheme=scheme,metric=metric,profiles=len(q),genes=q.gene.nunique(),variable_profiles=int(q.variable_blocks.gt(0).sum()),mobile_gains=q.mobile_gains.sum(),observed=q.observed.sum(),exact_mean=q.exact_mean.sum(min_count=1)))
        total.append(t[q.index].sum(0))
    return {'profiles':enrich(a,t), 'totals':enrich(pd.DataFrame(summary),np.stack(total,axis=0))}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='Refresh full reference results.')
    parser.add_argument('--quick',action='store_true',help='Check all original statistics and exact means using fewer draws.')
    args=parser.parse_args()
    if args.quick and args.write:parser.error('Quick mode is read-only.')
    for name,d in table(63 if args.quick else REPS).items():
        path=HERE/(name+'.csv')
        if args.write:d.to_csv(path,index=False,float_format='%.13g')
        else:
            saved=pd.read_csv(path,keep_default_na=False,na_values=[''])
            subset=d.columns[:d.columns.get_loc('replicates')] if args.quick else d.columns
            pd.testing.assert_frame_equal(d[subset],saved[subset],rtol=1e-10,atol=1e-10,check_dtype=False)
            print('Checked',name,len(d))
        if name=='totals':print(d[['panel','scheme','metric','observed','exact_mean','mean','q025','q975']].to_string(index=False))
        else:print(d[d.file.eq('HLH-2_SYS1049.csv')].to_string(index=False))
