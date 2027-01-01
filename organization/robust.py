"""Sharp anonymous bounds on family mixing relative to a conditional randomization."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import comb
import numpy as np
import pandas as pd
from organize import HERE, inputs

@lru_cache(None)
def poly(a,d,w):
    """Coefficients of (den*(1+z)^d + (num-den)*(1+z^d))^a."""
    if a==0:return (1,)
    out=[0]*(1+a*d)
    for j,k in enumerate(poly(a-1,d,w)):
        for i in range(d+1):
            out[j+i]+=k*(w.denominator*comb(d,i)+(w.numerator-w.denominator)*(int(i==d)+int(i==0)))
    return tuple(out)

@lru_cache(None)
def baseline(a,p,d,w):
    if d==0 or a==0:return F(0),F(1)
    n=a*d
    mixed=a*(1-F(comb(p,d)+comb(n-p,d),comb(n,d)))
    ratio=F((w.numerator**a)*comb(n,p),poly(a,d,w)[p])
    return mixed,ratio

def contribution(a,p,m,d,w):
    mean,ratio=baseline(a,p,d,w)
    return mean-m,ratio/(w**m)

def improve(best,key,v):
    if key not in best:best[key]=v
    else:
        u=best[key]
        best[key]=min(u[0],v[0]),min(u[1],v[1])

@lru_cache(None)
def block(ts,d,w):
    # At fixed negative-founder count a and selected positives p, both
    # criteria favor the largest feasible number of selected mixed families.
    best={(0,0):0}
    for t in ts:
        assert 0<=t<=d
        m=int(0<t<d)
        for (a,p),s in list(best.items()):
            key=a+1,p+t
            best[key]=max(best.get(key,-1),s+m)
    result={}
    for (a,p),s in best.items():
        improve(result,a,contribution(a,p,s,d,w))
    return result

def combine(u,v):
    return u[0]+v[0],u[1]*v[1]

def merge(left,right):
    out={}
    for i,v in left.items():
        for j,w in right.items():improve(out,i+j,combine(v,w))
    return out

ZERO=(F(0),F(1))
def profile(d,w=F(2)):
    n=int((d.call==0).sum())
    allcounts={0:ZERO}
    groups=defaultdict(list)
    for it in d.itertuples():
        groups[(it.branch,it.size,it.negative+it.positive)].append((it.positive,int(it.call==0)))
    branches=defaultdict(lambda:{0:ZERO})
    bneed=defaultdict(int)
    observed=annotated=ZERO
    for (b,s,k),g in groups.items():
        u=block(tuple(sorted(t for t,j in g)),k,w)
        allcounts=merge(allcounts,u)
        branches[b]=merge(branches[b],u)
        need=sum(j for t,j in g)
        bneed[b]+=need
        observed=combine(observed,contribution(need,sum(t*j for t,j in g),sum(j*(0<t<k) for t,j in g),k,w))
        annotated=combine(annotated,u[need])
    restricted=ZERO
    for b,a in bneed.items():restricted=combine(restricted,branches[b][a])
    rec=dict(anonymous=allcounts[n],branch=restricted,counts=annotated,linked=observed)
    for values in zip(*rec.values()):assert list(values)==sorted(values)
    return rec

WEIGHTS=(F(3,2),F(2),F(3))
def brute():
    totals=cases=merged=0
    for w in WEIGHTS:
        for d in range(4):
            for a in range(1,5):
                check=defaultdict(list)
                for bits in product([0,1],repeat=d*a):
                    t=sum(bits)
                    mixed=sum(0<sum(bits[j*d:(j+1)*d])<d for j in range(a))
                    check[t].append(mixed)
                for t,q in check.items():
                    mixed,ratio=baseline(a,t,d,w)
                    assert mixed==F(sum(q),len(q)) and sum(ratio/(w**m) for m in q)==len(q)
                    totals+=len(q)
                for ts in combinations_with_replacement(range(d+1),a):
                    true={}
                    for n in range(a+1):
                        for pick in combinations(ts,n):
                            score=contribution(n,sum(pick),sum(0<t<d for t in pick),d,w)
                            improve(true,n,score)
                        cases+=1
                    assert block(ts,d,w)==true
        for x in combinations_with_replacement(range(3),3):
            for y in combinations_with_replacement(range(4),3):
                true={}
                for choose in product([0,1],repeat=6):
                    z=ZERO
                    for k,t,calls in [(2,x,choose[:3]),(3,y,choose[3:])]:
                        picked=[v for v,j in zip(t,calls) if j]
                        z=combine(z,contribution(len(picked),sum(picked),sum(0<v<k for v in picked),k,w))
                    improve(true,sum(choose),z)
                assert merge(block(x,2,w),block(y,3,w))==true
                merged+=len(true)
    print('Checked',totals,'endpoint assignments,',cases,'single-block and',merged,'two-block count constraints over three weights.')

def main(write):
    brute()
    rows=[]
    for panel,f,d,old in inputs():
        assert set(d.call.unique()).issubset({0,1})
        for w in WEIGHTS:
            for rule,(gap,e) in profile(d,w).items():
                rows.append(dict(panel=panel,file=f,gene=old.gene,strain=old.strain if panel=='promoter' else f.split('_')[-1][:-4],
                  weight=float(w),information=rule,deficit=float(gap),evidence=float(e),
                  p_bound=min(1.,float(1/e)),adjusted=min(1.,float(160/e)),
                  deficit_exact=str(gap),evidence_exact=str(e),positive=int(gap>0),passes=int(e>=3200)))
    out=pd.DataFrame(rows)
    assert len(out)==160*4*3
    reference=pd.read_csv(HERE/'profiles.csv').query('scheme=="matched" and metric=="linked_mixed"')
    joined=reference.merge(out.query('information=="linked" and weight==2'),on=['panel','file'],validate='one_to_one')
    assert len(joined)==160 and np.allclose(joined.exact_mean-joined.observed,joined.deficit,atol=1e-9)
    summary=[]
    for (panel,w,rule),d in out.groupby(['panel','weight','information'],sort=False):
        s=d.groupby('gene').deficit.mean()
        summary.append(dict(panel=panel,weight=w,information=rule,profiles=len(d),genes=len(s),deficit=d.deficit.sum(),
           positive=d.positive.sum(),gene_balanced_sum=s.sum(),positive_genes=(s>1e-10).sum(),
           passes=d.passes.sum(),passing_genes=d.loc[d.passes==1].gene.nunique()))
    summary=pd.DataFrame(summary)
    print(summary.to_string(index=False))
    for fn,frame in [('concentration',out),('concentration_summary',summary)]:
        path=HERE/(fn+'.csv')
        if write:frame.to_csv(path,index=False,float_format='%.13g')
        else:pd.testing.assert_frame_equal(pd.read_csv(path),frame,rtol=1e-10,atol=1e-10,check_dtype=False)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
