"""Sharp bounds on anonymous summaries using integer arithmetic."""
from math import comb
from functools import lru_cache

def pairs(t):
    return sum(x*(x-1)//2 for x in t)

def pair_floor(p,n,r,c):
    """Theorem 1 with a pair upper limit in the positive pool only."""
    if r==0:return p
    lo,hi=0,p
    while lo<hi:
        k=(lo+hi)//2
        cost=sum(max(0,p-n*h,p-k-r*h) for h in range(1,p))
        if cost<=c:hi=k
        else:lo=k+1
    return lo

def gain(t,r):
    return sum(sorted(t,reverse=True)[r:])

def moment_floor(sizes,a,p,c,r):
    """Sharp count given sizes, occupied count, positive count and exact pairs.
    Place highest counts first. Checks on numbers of blocks above every height
    ensure that the resulting sorted list fits the available sizes.
    """
    sizes=tuple(sorted(sizes,reverse=True))
    if not a:
        if p or c:raise ValueError('inconsistent empty profile')
        return 0,()
    d=sizes[0]
    cap=[sum(z>=j for z in sizes) for j in range(d+1)]
    @lru_cache(None)
    def solve(h,b,u,v):
        # b occupied blocks still to place, u positives and v positive pairs.
        if b==0:return (0,()) if (u,v)==(0,0) else None
        if u<b or u>b*h or v<0:return None
        q,w=divmod(u,b)
        if v<b*q*(q-1)//2+w*q or 2*v>h*(u-b):return None
        used=a-b
        if h==1:
            if v or u!=b or a>cap[1]:return None
            return (b-min(b,max(0,r-used)),(1,)*b)
        best=None
        low=max(0,u-(h-1)*b)
        high=min(b,u//h,v//comb(h,2),cap[h]-used)
        if h==2:low=max(low,v)
        for x in range(high,low-1,-1):
            s=solve(h-1,b-x,u-h*x,v-comb(h,2)*x)
            if s is None:continue
            cost=h*(x-min(x,max(0,r-used)))+s[0]
            if best is None or cost<best[0]:best=(cost,(h,)*x+s[1])
        return best
    ans=solve(d,a,p,c)
    solve.cache_clear()
    if ans is None:raise ValueError('infeasible summaries')
    v,t=ans
    assert len(t)==a and pairs(t)==c and sum(t)==p and gain(t,r)==v
    assert all(x<=y for x,y in zip(t,sizes))
    return ans

def spectrum(t):
    return ' '.join(str(i) for i in sorted((x for x in t if x),reverse=True))

def compare(s,t,r,k):
    s=list(map(int,s));t=list(map(int,t));n=len(s)
    assert len(t)==n and all(0<=u<=v for u,v in zip(t,s)) and 0<=r<=n
    p=sum(t);a=sum(x>0 for x in t);c=pairs(t);g=gain(t,r)
    h=max(0,p-sum(sorted(s,reverse=True)[:r]));l=max(0,a-r)
    pc=pair_floor(p,n,r,c)
    if max(h,l,pc)==g: w,alt=g,tuple(sorted((x for x in t if x),reverse=True))
    else:w,alt=moment_floor(s,a,p,c,r)
    assert max(h,l,pc)<=w<=g
    def budget(z):return 0 if r==0 and p>k else z if z<=p else -1
    return dict(n=n,R=r,P=p,A=a,H=h,L1=l,HA=max(h,l),Cplus=c,pair=pc,
        joint=w,G=g,K=k,hmax=max(t),cap8=budget(8*r+k+1) if n*8>=p else -1,
        spec0=budget(p-g+k+1),spec1=budget(p-g+k+3),
        sizes=spectrum(s),observed=spectrum(t),witness=spectrum(alt))
