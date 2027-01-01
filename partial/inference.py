"""Exact projection of a two-limit null onto residual positive labels.
All positive counts in already delineated mixed families are retained.
Only residual positives are sampled. Unused founders may have zero output.
"""
from math import comb
from collections import defaultdict,Counter
from itertools import accumulate
from pathlib import Path
from functools import lru_cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'atlas'))
from design import reference,balanced,tails

def pairs(t):
    return sum(comb(x,2) for x in t)

def classes(N,R,w,B,J):
    a=len(w)
    if not (1<=a<N and min(w)>0 and 0<=R<=N and B>=1 and J>=0):
        raise ValueError('Need 1..N-1 mixed families and nonempty positive remainder')
    cost=[0]+list(accumulate(sorted(w)))
    return [(j,R-a+j,cost[j]) for j in range(max(0,a-R),1+min(a,J,N-R))]

def qbound(x,rows):
    """Use all count-compatible rows for a full census or projected rows for a sample."""
    p=[0]+list(accumulate(sorted(x,reverse=True)))
    return min(b+p[-1]-p[min(r,len(x))] for j,r,b in rows)

def dual(x,rows):
    return max(sum(min(z,h) for z in x)-max(r*h-b for j,r,b in rows)
               for h in range(max(x,default=0)+1))

def project(rows,B,K):
    return [(j,r,b) for j,r,b in rows if b<=K and (r>0 or b+B<=K)]

def light(n,B,r,L):
    return tuple(reference(n,r,B,L) if L<B else balanced(B,n))

def budget(t,rows,K,e=0,h=None):
    """0 means null already empty. -1 means no separating policy."""
    B=sum(t)
    if h is not None and h*len(t)<B:raise ValueError('empty alternative')
    if not rows:return 0
    if any(r==0 for _,r,b in rows):return -1
    top=[0]+list(accumulate(sorted(t,reverse=True)))
    k=1+2*e+max(K-b+(min(B,h*r) if h is not None else top[r]) for j,r,b in rows)
    return k if k<=B else -1

def partial(N,R,w,t,J,K):
    n=N-len(w);B=sum(t)
    assert len(t)==n and min(t)>=0 and K>=0
    rows=classes(N,R,w,B,J);pj=project(rows,B,K)
    records=[dict(j=j,slots=r,spent=b,left=K-b,lower=pairs(light(n,B,r,K-b)),
                  spectrum=light(n,B,r,K-b)) for j,r,b in pj]
    q=qbound(t,rows) if rows else None
    if rows:assert q==dual(t,rows)
    return dict(q=q,rows=records,minimum_pairs=min((x['lower'] for x in records),default=None),
        pairs=pairs(t),spec=budget(t,pj,K),spec1=budget(t,pj,K,1),cap8=budget(t,pj,K,h=8) if 8*n>=B else None)

def exact_tails(x,rows,limit):
    """Integer tail arrays of min_j b_j+k-C_{r_j}(s) for a fixed joint null.
    Track only the largest r_max sample counts. For each k all k-subsets
    have equal weight. Positive J bounds with small residual ranks are ideal.
    """
    m=max(r for j,r,b in rows)
    top=(0,)*m
    tabs=[defaultdict(int) for _ in range(limit+1)];tabs[0][top]=1
    used=0
    @lru_cache(None)
    def step(o,i):
        if m==0 or i<=o[-1]:return o
        return tuple(sorted(o[:-1]+(i,),reverse=True))
    for v in sorted(x):
        if not v:continue
        weight=[comb(v,i) for i in range(v+1)]
        for k in range(min(limit-1,used),-1,-1):
            for t,c in tabs[k].items():
                for i in range(1,min(v,limit-k)+1):
                    tabs[k+i][step(t,i)]+=c*weight[i]
        used+=v
    offset=max(b for j,r,b in rows)
    qs=[]
    for k,u in enumerate(tabs):
        cnt=[0]*(offset+k+2)
        for t,c in u.items():
            y=min(b+k-sum(t[:r]) for j,r,b in rows)
            cnt[y]+=c
        for z in range(len(cnt)-2,-1,-1):cnt[z]+=cnt[z+1]
        assert cnt[0]==comb(used,k)
        qs.append(cnt)
    step.cache_clear()
    return qs

def curves(N,R,w,t,J,K,denoms):
    B=sum(t);n=N-len(w)
    rows=project(classes(N,R,w,B,J),B,K)
    assert rows and min(x[1] for x in rows)>0
    refs={j:light(n,B,r,K-b) for j,r,b in rows}
    def laws(x):return exact_tails(x,rows,B),tails(x,B)
    ns={j:laws(x) for j,x in refs.items()}
    alt=laws(t)
    for k in range(B+1):
        total=comb(B,k)
        for den in denoms:
            z=dict(k=k,den=den)
            for i,name in enumerate(['joint','distinct']):
                a=alt[i][k]
                worst=[max(l[i][k][h] for l in ns.values()) for h in range(len(a))]
                crit=next(h for h,v in enumerate(worst) if v*den<=total)
                z.update({name+'_critical':crit,name+'_size':worst[crit]/total,
                    name+'_power':a[crit]/total,name+'_worst_j':max(ns,key=lambda j:ns[j][i][k][crit])})
            d=alt[0][k];z['sample_proof']=d[K+1]/total if K+1<len(d) else 0.
            yield z
