"""Direct finite checks of the mixed-family reduction, including incompatible strata."""
from itertools import combinations,combinations_with_replacement,product
from inference import *
from paired import pairtails

@lru_cache(None)
def lists(n,B):
    return [x for x in combinations_with_replacement(range(B+1),n) if sum(x)==B]

@lru_cache(None)
def subs(t):
    z=defaultdict(Counter)
    for x in product(*(range(i+1) for i in t)):
        w=1
        for a,b in zip(t,x):w*=comb(a,b)
        z[sum(x)][tuple(sorted(x,reverse=True))]+=w
    return z

@lru_cache(None)
def get(t,rows):
    q=exact_tails(t,rows,sum(t));r=subs(t)
    for k,z in enumerate(q):
        for h,v in enumerate(z):
            assert v==sum(m for a,m in r[k].items() if qbound(a,rows)>=h)
        c=pairtails(t,k)
        for h,v in enumerate(c):
            assert v==sum(m for a,m in r[k].items() if pairs(a)<=h)
    return q

def direct(w,t,R,J):
    v=w+t
    return min(sum(v[i] for i in neg) for neg in combinations(range(len(v)),len(v)-R)
               if sum(i<len(w) for i in neg)<=J)
ct=Counter()
for n in (2,3):
    for a in (1,2):
        N=n+a
        for w in combinations_with_replacement((1,2,3),a):
            for R in range(1,N):
                for B in range(1,6):
                    for J in range(max(0,a-R),a+1):
                        rows=classes(N,R,w,B,J)
                        exact={t:direct(w,t,R,J) for t in lists(n,B)}
                        for t,v in exact.items():
                            assert qbound(t,rows)==v==dual(t,rows)
                            ct['joint_census']+=1
                        for K in range(B+sum(w)+1):
                            null=[t for t,v in exact.items() if v<=K]
                            pj=tuple(project(rows,B,K))
                            assert bool(null)==bool(pj)
                            ct['projections']+=1
                            if not null:continue
                            refs=[tuple(sorted(light(n,B,r,K-b))) for j,r,b in pj]
                            assert set(refs)<=set(null)
                            assert min(map(pairs,refs))==min(map(pairs,null))
                            if all(r for j,r,b in pj):
                                laws={t:get(t,pj) for t in null}
                                for k in range(B+1):
                                    assert [*map(max,zip(*(laws[t][k] for t in refs)))]==[*map(max,zip(*(q[k] for q in laws.values())))]
                                    ct['tail_envelopes']+=1
                            # L1/2 distance on optimally relabeled sample histograms.
                            if B>4:continue
                            samples=[set(u for t in null for u in subs(t)[k]) for k in range(B+1)]
                            for t in exact:
                                for e in (0,1):
                                    g=next((k for k,states in enumerate(samples) if all(sum(abs(a-b) for a,b in zip(x,y))>4*e for x in subs(t)[k] for y in states)),-1)
                                    assert g==budget(t,pj,K,e)
                                    ct['spectrum_budgets']+=1
                            for h in range(1,B+1):
                                if n*h<B:continue
                                alt=[t for t in exact if max(t)<=h]
                                a0=next((k for k,states in enumerate(samples) if all(max(x)>h for x in states)),-1)
                                assert alt and a0==budget(alt[0],pj,K,h=h)
                                ct['cap_budgets']+=1
print('Direct checks passed',dict(ct))
