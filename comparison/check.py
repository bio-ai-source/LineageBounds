"""Small-instance enumeration and cross-checks against the main analyses."""
from itertools import product,combinations,combinations_with_replacement
from pathlib import Path
import pandas as pd
import sys
from summary import moment_floor, gain, pairs, pair_floor
from joint import curve,unpaired
root=Path(__file__).resolve().parents[1]

def exhaustive():
    counts=budgets=assignments=joint=separate=0
    for n in range(1,6):
        for s in combinations_with_replacement(range(5),n):
            hist={};occ={};free={}
            for t in product(*(range(x+1) for x in s)):
                key=sum(z>0 for z in t),sum(t),pairs(t)
                a,p,c=key
                spec=tuple(sorted(t,reverse=True))
                hist.setdefault(key,set()).add(spec)
                occ.setdefault((a,p),set()).add(spec)
                free[spec]=min(free.get(spec,n),sum(0<x<y for x,y in zip(t,s)))
                assignments+=1
            for (a,p,c),ts in hist.items():
                for r in range(n+1):
                    v,alt=moment_floor(s,a,p,c,r)
                    assert v==min(sum(t[r:]) for t in ts)
                    assert max(0,p-sum(s[::-1][:r]),a-r)==min(sum(t[r:]) for t in occ[a,p])
                    counts+=1
            for spec,u in free.items():
                assert unpaired(s,spec,0)==u
                separate+=1
    for n in range(1,7):
        for q in combinations_with_replacement([(0,0),(1,0),(0,1),(1,1),(2,0),(2,1),(3,2)],n):
            for r in range(n+1):
                check={}
                for safe in combinations(range(n),r):
                    out=[(a,b) for i,(a,b) in enumerate(q) if i not in safe]
                    j=sum(a>0 and b>0 for a,b in out)
                    check[j]=min(check.get(j,10**6),sum(a for a,b in out))
                assert curve(*zip(*q),r)==check
                joint+=1
    for n in range(2,5):
        for p in range(1,9):
            table=[t for t in combinations_with_replacement(range(p+1),n) if sum(t)==p]
            for t in table:
                for r in range(1,n+1):
                    assert pair_floor(p,n,r,pairs(t))==min(gain(y,r) for y in table if pairs(y)<=pairs(t))
                    worst=[p+1]*(p+1)
                    for q in product(*(range(x+1) for x in t)):
                        d=min(sum(x for j,x in enumerate(q) if j not in good) for good in combinations(range(n),r))
                        worst[sum(q)]=min(worst[sum(q)],d)
                    for k in range(p+1):
                        for e in range(3):
                            b=next((j for j,y in enumerate(worst) if y>k+2*e),-1)
                            pred=p-gain(t,r)+k+2*e+1
                            assert b==(pred if pred<=p else -1)
                            budgets+=1
    print('Checked',assignments,'allocations,',counts,'summary minima,',budgets,'reference budgets,',joint,'joint curves,',separate,'unpaired minima')

def verify(folder):
    def read(path):return pd.read_csv(path,keep_default_na=False)
    for f in ['protein','promoter','frontiers','ABarapa','ABarapa_names']:
        pd.testing.assert_frame_equal(read(folder/(f+'.csv')),read(root/'comparison/results'/(f+'.csv')))
    t=pd.read_csv(folder/'protein.csv')
    ep=pd.read_csv(folder/'promoter.csv')
    d=pd.read_csv(root/'atlas/results/definitions.csv')
    a=pd.read_csv(root/'epic/epic_bounds.csv').query('level==300 and cohort=="promoter" and view=="primary"')
    for l,m,keys in [(t[t.frame=='all'],d,['file','view']),(ep,a,['file'])]:
        u=l.merge(m,on=keys,validate='one_to_one',suffixes=('','_ref'))
        assert len(u)==len(l)==len(m)
        for col in ['G','H','R','T','L1','A','m','linked_mixed']:
            assert (u[col]==u[col+'_ref']).all(),col
        assert (u.mixed==u.mixed_min).all() and (u.P==u.B).all()
    sc=pd.read_csv(root/'atlas/results/intestinal_screen.csv')
    u=t[t.frame=='outside'].merge(sc,on=['file','view'],validate='one_to_one')
    assert len(u)==len(sc)==2320 and (u.G==u.g_anon).all() and (u.L1==u.l_anon).all()
    assert (u.H>=u.h_anon).all()
    print('Verified primary and sensitivity estimates against reference calculations.')
if __name__=='__main__':
    exhaustive()
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else root/'comparison/results')
