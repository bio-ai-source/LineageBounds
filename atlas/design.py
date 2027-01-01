"""Exact power of anonymous labels for testing whether gains exceed 5% of the endpoints.

python atlas/design.py [--out FOLDER]
The input is the reporter landmark table. The comparison covers the 70 protein profiles
with more than 50 positive endpoints in which the founder states alone leave the null
hypothesis open. HLH-2 and LAG-1 are also evaluated with single-frame and trailing calls.
Every number of labels is a separate fixed design. The common cutoff is 0.05/580.

uniform_all      labels from all endpoints, calibrated number of distinct families
conditional_pos  the positive-endpoint test applied to the positives of a uniform sample
exact            labels from positive endpoints, calibrated number of distinct families
partition        labels from positive endpoints, k minus the R largest sampled families > K
combined         rejection by either of the last two rules
"""
from pathlib import Path
from itertools import combinations
from math import comb, fsum
from collections import Counter,defaultdict
import sys
from random import Random
import argparse
import pandas as pd
import numpy as np

BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent))
from lineagebounds import least_concentrated
CASES=('HLH-2_SYS1049.csv','LAG-1_SYS671.csv')
DEN=11600
LIMIT=50


def require(ok,msg):
    if not ok:
        raise ArithmeticError(msg)


def balanced(total,n):
    q,r=divmod(total,n)
    return [q+1]*r+[q]*(n-r)


def reference(n,r,b,K):
    """Least-concentrated spectrum of positive-family counts under the null."""
    require(n>=r>0 and b>K,('unsupported reference',n,r,b,K))
    g=balanced(b,n)
    if sum(g[r:])>K:
        g=balanced(b-K,r)+balanced(K,n-r)
    require(sum(g)==b and sorted(g,reverse=True)==g,'invalid spectrum')
    # Check every capacity against the independent closed-form deficit.
    for h in range(1,max(g)+2):
        require(sum(max(0,a-h) for a in g)==max(0,b-n*h,b-K-r*h),'capacity profile')
    return g


def tails(counts,limit):
    """Number of k-subsets with at least d distinct labels, for all (k,d)."""
    tab=[defaultdict(int) for _ in range(limit+1)]
    tab[0][0]=1
    used=0
    for size in sorted(counts):
        if not size:
            continue
        weights=[comb(size,j) for j in range(size+1)]
        for k in range(min(used,limit-1),-1,-1):
            for j in range(1,min(size,limit-k)+1):
                row=tab[k+j]
                for d,v in tab[k].items():
                    row[d+1]+=v*weights[j]
        used+=size
    result=[]
    for k,row in enumerate(tab):
        upper=[0]*(k+2)
        for j in range(k,-1,-1):
            upper[j]=upper[j+1]+row.get(j,0)
        require(upper[0]==comb(used,k),('subset count',k,counts))
        result.append(upper)
    return result


def partition_powers(counts,r,K,cuts,actual,limit):
    """Integer rejection counts for the full observed partition and the union.

    If sampled family sizes are s[1]>=s[2]>=..., at most the first r can be
    assigned to possibly positive founders. Thus k-sum(s[:r])>K is impossible
    under the null. The union with the calibrated test has the same null
    probability as the latter. We only need to enumerate extra rejections,
    those with D <= r+K. In this region rejection requires *more* than r
    doubletons or larger families, otherwise k-sum(s[:r]) <= D-r (for D>=r).
    We can therefore pad the top r sizes from below by 2, including unseen
    families. This never creates or removes an extra rejection and keeps
    only a small set of possible states. Every transition uses integer
    binomial weights for sampling without replacement.
    """
    b=sum(counts)
    ceiling=r+K
    partition=[0]+[actual[k][min(k,ceiling)+1] for k in range(1,limit+1)]
    combined=[0]+[actual[k][cuts[k]] for k in range(1,limit+1)]
    sizes=sorted(z for z in counts if z)
    if sum(sizes[:-r])<=K or 2*r+K>=limit:
        return partition,combined
    # Above cap even the largest possible top r cannot cover k-K reads.
    cap=min(limit,K+sum(sizes[-r:]))
    for k in range(cap+1,limit+1):
        partition[k]=combined[k]=comb(b,k)
    if cap<=2*r+K:
        return partition,combined
    dp=[defaultdict(int) for _ in range(cap+1)]
    dp[0][(0,(2,)*r)]=1
    transitions={}
    used=0
    for size in sizes:
        weights=[comb(size,j) for j in range(size+1)]
        for k in range(min(used,cap-1),-1,-1):
            for (d,top),ways in dp[k].items():
                if d==ceiling:
                    continue
                if top not in transitions:
                    ends=[top]
                    for j in range(1,max(sizes)+1):
                        nxt=top if j<=top[0] else tuple(sorted(top[1:]+(j,)))
                        if sum(nxt)+K>=cap:
                            break  # top-r mass cannot subsequently fall
                        ends.append(nxt)
                    transitions[top]=ends
                ends=transitions[top]
                for j in range(1,min(size,cap-k,len(ends)-1)+1):
                    dp[k+j][(d+1,ends[j])]+=ways*weights[j]
        used+=size
    for k in range(2*r+K+1,cap+1):
        for (d,top),count in dp[k].items():
            if sum(top)+K<k:
                partition[k]+=count
                if d<cuts[k]:
                    combined[k]+=count
    return partition,combined


def case_partition_powers(counts,r,K,cuts,actual):
    """Alternative exact algorithm for all budgets of the two case studies.

    Write d_h for the number of sampled families of size >= h. The sampled
    partition bound equals max_h (sum_{i<=h} d_i - h*r), with 0 included.
    The population spectra in these cases have at most r families of size
    four or more. Thus it suffices to count first crossings at heights 1,
    2 and 3. At height 1 the crossing is the ceiling rule. A first crossing
    at h>=2 requires d_h>r. Subsets for which this has become impossible
    are discarded. We also retain d_1 to form the union without duplication.
    """
    b=sum(counts)
    ceiling=r+K
    require(sum(t>=4 for t in counts)<=r,'case requires a fourth height')
    part=[0]+[actual[k][min(k,ceiling)+1] for k in range(1,b+1)]
    both=[0]+[actual[k][cuts[k]] for k in range(1,b+1)]
    for h in (2,3):
        remaining=sum(t>=h for t in counts)
        if remaining<=r:
            continue
        dp=[{(0,0,0):1}]
        for size in sorted((t for t in counts if t),key=lambda x:(x<h,x)):
            remaining-=size>=h
            steps=[(j,int(j>0),int(j>1),int(h==3 and j>2),comb(size,j))
                   for j in range(size+1)]
            nxt=[defaultdict(int) for _ in range(len(dp)+size)]
            for k,row in enumerate(dp):
                for (d,f,g),w in row.items():
                    for j,a,u,v,weight in steps:
                        x,y,z=d+a,f+u,g+v
                        if x>ceiling or (h==3 and x+y>2*r+K):
                            break
                        if (y if h==2 else z)+remaining<=r:
                            continue
                        nxt[k+j][(x,y,z)]+=w*weight
            dp=nxt
        for k,row in enumerate(dp):
            for (d,f,g),w in row.items():
                if d+f+g>h*r+K:
                    part[k]+=w
                    if d<cuts[k]:
                        both[k]+=w
    return part,both


def check_partitions():
    """Compare both pruned recurrences with direct enumeration of small samples."""
    rng=Random(1676)
    cases=draws=0
    for _ in range(400):
        n=rng.randint(2,9)
        r=rng.randint(1,n)
        b=rng.randint(3,14)
        K=rng.randint(0,b-1)
        labels=rng.choices(range(n),k=b)
        counts=list(Counter(labels).values())
        if sum(t>=4 for t in counts)>r:
            continue  # common domain of the two recurrences
        cases+=1
        cuts=[1]+[rng.randint(1,min(k,r+K)+1) for k in range(1,b+1)]
        actual=tails(counts,b)
        part,both=partition_powers(counts,r,K,cuts,actual,b)
        require((part,both)==case_partition_powers(counts,r,K,cuts,actual),
                'small example recurrence disagreement')
        for k in range(1,b+1):
            p=q=0
            for subset in combinations(labels,k):
                draws+=1
                sizes=sorted(Counter(subset).values(),reverse=True)
                p+=sum(sizes[r:])>K
                q+=sum(sizes[r:])>K or len(sizes)>=cuts[k]
            require((part[k],both[k])==(p,q),'small example enumeration disagreement')
    print('Exact partition checks passed for',cases,'small populations and',draws,'subsets.')


def uniform_powers(sizes,n,b,r,K,limit):
    """Power of the distinct-family test for uniform samples of all endpoints."""
    m=sum(sizes)
    null=least_concentrated([max(0,m-n*h,b-K-r*h) for h in range(m+1)])
    require(sum(null)==m and len(null)<=n,'reference for all endpoints')
    ref,obs=tails(null,limit),tails(sizes,limit)
    powers=[0.]
    for k in range(1,limit+1):
        cut=next(j for j,a in enumerate(ref[k]) if DEN*a<=comb(m,k))
        powers.append(obs[k][cut]/comb(m,k))
    return powers


def evaluate(file,d,view):
    x=d.loc[d.side=='x'].sort_values('cell').set_index('cell')
    y=d.loc[d.side=='y'].sort_values('cell').set_index('cell')
    n,m=len(x),len(y)
    require(x.index.is_unique and y.index.is_unique,'duplicate cell')
    parent=x.index.get_indexer(y.founder)
    require(min(parent)>=0,'unknown family')
    states=x[view].to_numpy()
    selected=y[view].to_numpy()==1
    r=int(sum(states!=0))  # positive or uncertain at the first landmark
    b=int(selected.sum())
    K=m//20
    if r==0 and b>K:
        return 'support'
    if b<=LIMIT:
        return 'small'
    counts=np.bincount(parent[selected],minlength=n).tolist()
    T=sum(s for s,state in zip(counts,states) if state==0)
    A=sum(s>0 for s in counts)
    ceiling=r+K
    detail=dict(file=file,gene=file.split('_')[0],view=view,n=n,m=m,R=r,B=b,K=K,T=T,
                A=A,above_null=T>K,ceiling=ceiling)
    limit=b if file in CASES else LIMIT
    null=tails(reference(n,r,b,K),limit)
    actual=tails(counts,limit)
    curves=[]
    for k in range(1,limit+1):
        v,w=null[k],actual[k]
        total=comb(b,k)
        upper=min(k,n,ceiling)
        require(v[upper]>0 and v[upper+1]==0,'wrong support')
        cut=next(j for j,a in enumerate(v) if DEN*a<=total)
        # Ceiling-only rule: reject if D_k > R+K. The rejection probability
        # under the null is zero. The exact test includes all such samples.
        hard=w[upper+1]
        require(cut<=upper+1 and w[cut]>=hard,'non-nested rejection regions')
        if T<=K:
            require(hard==0 and DEN*w[cut]<=total,'null rejection bound')
        curves.append(dict(file=file,gene=detail['gene'],view=view,k=k,critical=cut,
                           size=v[cut]/total,power=w[cut]/total,ceiling_power=hard/total,
                           increment=(w[cut]-hard)/total))
        if k==LIMIT:
            result=dict(**detail,k=k,critical=cut,size=v[cut]/total,power=w[cut]/total,
                        ceiling_power=hard/total,increment=(w[cut]-hard)/total)
    sizes=np.bincount(parent,minlength=n).tolist()
    whole=uniform_powers(sizes,n,b,r,K,LIMIT)
    for k in range(1,LIMIT+1):
        # Number of positives in a uniform sample of k endpoints.
        mixed=fsum(comb(b,j)*comb(m-b,k-j)/comb(m,k)*curves[j-1]['power'] for j in range(1,k+1))
        curves[k-1].update(uniform_all=whole[k],conditional_pos=mixed)
    cuts=[0]+[t['critical'] for t in curves]
    part,both=partition_powers(counts,r,K,cuts,actual,LIMIT)
    if file in CASES:
        pc,bc=case_partition_powers(counts,r,K,cuts,actual)
        require(part==pc[:LIMIT+1] and both==bc[:LIMIT+1],'case algorithm disagreement')
        part,both=pc,bc
    for k,curve in enumerate(curves,1):
        total=comb(b,k)
        cal=actual[k][cuts[k]]
        simple=actual[k][min(k,ceiling)+1]
        require(simple<=part[k]<=both[k]<=total and cal<=both[k]<=cal+part[k]-simple,
                ('partition comparison',file,k))
        require(part[k]*k>=part[k-1]*(b-k+1),('nonmonotone partition power',file,k))
        if T<=K:
            require(part[k]==0 and both[k]==cal,('null partition',file,k))
        if k==LIMIT:
            result.update(partition_power=part[k]/total,combined_power=both[k]/total)
        curve.update(partition_power=part[k]/total,combined_power=both[k]/total)
    if file in CASES:
        require(T>K and A>ceiling and curves[-1]['ceiling_power']==1,'case alternative')
        # Exact powers can decrease when the integer critical value increases.
        for key,abbr in [('power',''),('ceiling_power','ceiling_'),
                         ('partition_power','partition_'),('combined_power','combined_')]:
            for pct in (80,90):
                result[abbr+'first'+str(pct)]=min(t['k'] for t in curves if t[key]>=pct/100)
                result[abbr+'stable'+str(pct)]=1+max([0]+[t['k'] for t in curves if t[key]<pct/100])
    return result,curves


def run(out):
    check_partitions()
    d=pd.read_csv(BASE/'inputs'/'reporter_landmarks.csv.gz')
    selected=[]
    short=forced=0
    primary=[]
    cases=[]
    case_curves=[]
    for file,g in d.groupby('file',sort=True):
        for view in (('adjusted','now','trail') if file in CASES else ('adjusted',)):
            z=evaluate(file,g,view)
            if isinstance(z,str):
                require(file not in CASES,'case ineligible')
                forced+=z=='support'
                short+=z=='small'
                continue
            result,curve=z
            if file in CASES:
                cases.append(result)
                case_curves.extend({k:v for k,v in c.items() if k not in ('uniform_all','conditional_pos')} for c in curve)
            if view!='adjusted':
                continue
            selected.append({k:v for k,v in result.items() if 'first' not in k and 'stable' not in k})
            primary.extend(curve[:LIMIT])
    require((len(selected),forced,short)==(70,43,177),'eligibility counts')
    require(len(cases)==6 and len(case_curves)==sum(t['B'] for t in cases),'case coverage')
    prof=pd.DataFrame(selected)
    require(prof.above_null.sum()==41,'recorded gains above the null')
    budgets=[]
    for k,sub in pd.DataFrame(primary).groupby('k'):
        t=sub.merge(prof[['file','above_null','ceiling']],on='file',validate='1:1')
        require(len(t)==70,'budget profiles')
        total=lambda c:fsum(t[c])
        budgets.append(dict(k=k,profiles=len(t),above_null=int(t.above_null.sum()),
            uniform_all=total('uniform_all'),conditional_pos=total('conditional_pos'),exact=total('power'),
            partition=total('partition_power'),combined=total('combined_power'),
            false_combined=fsum(t.loc[~t.above_null,'combined_power'])))
    tables={'design_profiles50':prof,'design_budgets':pd.DataFrame(budgets),
            'design_case_curves':pd.DataFrame(case_curves),'design_cases':pd.DataFrame(cases)}
    out.mkdir(parents=True,exist_ok=True)
    for name,tab in tables.items():
        tab.to_csv(out/(name+'.csv'),index=False,float_format='%.15g')
    print(tables['design_budgets'].tail(1).to_string(index=False))
    print(tables['design_cases'].T.to_string())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=BASE/'results',help='Folder for design_*.csv files')
    run(parser.parse_args().out)
