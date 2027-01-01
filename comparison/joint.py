"""Joint endpoint and mixed-family bounds for anonymous terminal groups."""
from collections import Counter
from itertools import accumulate

def curve(t,negative,r):
    """Map each attainable mixed count to its exact minimum endpoint count."""
    m=sorted((int(x) for x,y in zip(t,negative) if x>0 and y>0),reverse=True)
    u=sorted((int(x) for x,y in zip(t,negative) if x==0 or y==0),reverse=True)
    if len(t)!=len(negative) or not 0<=r<=len(t):raise ValueError('Invalid dimensions')
    left=[0]+list(accumulate(m));right=[0]+list(accumulate(u))
    return {len(m)-b:sum(t)-left[b]-right[r-b]
            for b in range(min(len(m),r),max(0,r-len(u))-1,-1)}

def unpaired(s,t,r):
    """Minimum mixed count when sizes and positive counts are unpaired.
    Only for complete endpoint calls. Any nonpositive endpoint is negative.
    """
    z=Counter(x for x in t if x>0)
    return max(0,sum(z.values())-sum((z & Counter(s)).values())-r)

def describe(s,t,negative,x):
    s,t,v,x=[list(map(int,y)) for y in (s,t,negative,x)]
    assert len(s)==len(t)==len(x)==len(v)
    r=sum(a!=0 for a in x)
    assert all(0<=a and 0<=b and a+b<=c for a,b,c in zip(t,v,s))
    q=curve(t,v,r)
    G=min(q.values());lo=min(q)
    J=min(z for z in q if q[z]==G)
    obs=sum(a>0 and b>0 and d==0 for a,b,d in zip(t,v,x))
    T=sum(a for a,d in zip(t,x) if d==0)
    assert G==sum(sorted(t,reverse=True)[r:]) and q[obs]<=T
    assert lo==max(0,sum(a>0 and b>0 for a,b in zip(t,v))-r)
    complete=sum(t)+sum(v)==sum(s)
    separate=unpaired(s,t,r) if complete else -1
    assert separate<=lo and (J==lo)==(G==q[lo])
    return dict(complete=complete,separate=separate,mixed=lo,at_min_gain=J,
                at_min_mixed=q[lo],linked_mixed=obs),q
