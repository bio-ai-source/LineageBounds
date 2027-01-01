"""Integer probabilities for a sampled pair count."""
from inference import *
def pairtails(counts,k):
    B=sum(counts)
    d=[defaultdict(int) for _ in range(k+1)];d[0][0]=1
    used=0
    for x in sorted(counts):
        if not x:continue
        term=[(i,comb(i,2),comb(x,i)) for i in range(1,min(x,k)+1)]
        for m in range(min(k-1,used),-1,-1):
            if not d[m]:continue
            for i,n,a in term[:k-m]:
                z=d[m+i]
                for b,c in d[m].items():z[b+n]+=a*c
        used+=x
    assert sum(d[k].values())==comb(B,k)
    return tuple(accumulate(d[k][i] for i in range(1+comb(k,2))))
def testpair(n,B,t,rows,K,k,den=20):
    m=comb(B,k)
    q=[pairtails(light(n,B,r,K-b),k) for j,r,b in rows]
    crit=next(i for i in range(1+comb(k,2)) if max(w[i] for w in q)*den>m)-1
    return 0 if crit<0 else pairtails(t,k)[crit]/m
