"""Enumerate all competing limits, and compare fixed designs on masked profiles."""
from inference import *
import pandas as pd
import argparse
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'organization'))
from organize import inputs
def hyper(B,k,l):
    d=[comb(l,x)*comb(B-l,k-x) for x in range(k+1)]+[0]
    for x in range(k-1,-1,-1):d[x]+=d[x+1]
    assert d[0]==comb(B,k)
    return d
def hg_cut(B,k,rows,K,den):
    return min(K+1,max(b+next(i for i,z in enumerate(hyper(B,k,min(B,K-b))) if z*den<=comb(B,k)) for j,r,b in rows))
def fixed(N,R,w,t,J,K,k=15,den=20):
    B=sum(t);n=len(t);m=comb(B,k)
    rows=project(classes(N,R,w,B,J),B,K)
    assert rows and min(r for j,r,b in rows)>0 and k<=B
    A=exact_tails(t,rows,k)[k];D=tails(t,k)[k]
    hv=hg_cut(B,k,rows,K,den)
    hs=hd=0
    for j,r,b in rows:
        g=light(n,B,r,K-b)
        hs=max(hs,next(i for i,z in enumerate(exact_tails(g,rows,k)[k]) if z*den<=m))
        hd=max(hd,next(i for i,z in enumerate(tails(g,k)[k]) if z*den<=m))
    assert hs<=hv
    def rate(i):return A[i]/m if i<len(A) else 0.
    return dict(joint=rate(hs),distinct=D[hd]/m,hypergeom=rate(hv),proof=rate(K+1),k=k,
        qcrit=hs,hcrit=hv,dcrit=hd)
@lru_cache(None)
def pairmin(n,B,r,K):
    return pairs(light(n,B,r,K))
def table():
    tests=[];overview=[];foc=[];demo=[]
    for panel,name,d,o in inputs():
        N=int(o.n);R=int(o.R);G=int(o.G);j0=int(o.mixed);jg=int(o.at_min_gain)
        z=(d.positive>0)&(d.negative>0)
        w=sorted(map(int,d.positive[z]));t=sorted(map(int,d.positive[~z]),reverse=True)
        n=len(t);B=sum(t)
        if jg==j0: continue
        assert w and B and n>=1
        key=dict(panel=panel,file=name,gene=o.gene,N=N,R=R,a=len(w),B=B,G=G,j0=j0,jG=jg)
        if name=='HLH-2_SYS1049.csv':
            kw=dict(N=N,R=R,w=w,t=t,J=N//10,K=int(o.m)//10)
            demo=pd.DataFrame(curves(**kw,denoms=[20,11600]))
            hrows=project(classes(N,R,w,B,kw['J']),B,kw['K'])
            vals=exact_tails(t,hrows,B)
            demo['hypergeom']=[vals[k][min(len(vals[k])-1,hg_cut(B,k,hrows,kw['K'],den))]/comb(B,k) for k,den in zip(demo.k,demo.den)]
            assert (demo.joint_power>=demo.hypergeom).all()
            assert abs(demo.query('k==15 and den==20').joint_power.iloc[0]-fixed(**kw)['joint'])<1e-12
            for J in range(j0,jg+1):
                K=int(o.m)//10
                r=partial(N,R,w,t,J,K)
                foc.append(dict(J=J,K=K,q=r['q'],minimum_pairs=r['minimum_pairs'],pairs=r['pairs'],spec=r['spec'],cap8=r['cap8'],spec1=r['spec1']))
            print('Targeted example',partial(**kw))
        for J in range(j0,jg):
            rows=classes(N,R,w,B,J);q=qbound(t,rows)
            assert q==dual(t,rows) and q>G
            for K in range(G,q):
                r=project(rows,B,K)
                if r: assert all(v>0 and b+B>K for j,v,b in r)
                ca=sum(x>0 for x in t)
                oc=min((b+max(0,ca-v) for j,v,b in r),default=B+K+1)
                C=pairs(t)
                pc=min((pairmin(n,B,v,K-b) for j,v,b in r),default=None)
                bud=budget(t,r,K)
                assert 0<=bud<=B
                tests.append(dict(panel=panel,file=name,J=J,K=K,q=q,empty=int(not r),occupancy=int(oc>K),
                       pair=int(pc is None or pc>C),pairs=C,pair_limit=pc,budget=bud,cap8=budget(t,r,K,h=8) if n*8>=B else None))
        overview.append(key)
    return {'profiles':pd.DataFrame(overview),'limits':pd.DataFrame(tests),
            'hlh2_power':demo,'hlh2_limits':pd.DataFrame(foc)}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--write',action='store_true')
    args=p.parse_args()
    tables=table()
    for fn,data in tables.items():
        dest=HERE/(fn+'.csv')
        if args.write:data.to_csv(dest,index=False,float_format='%.13g')
        else:pd.testing.assert_frame_equal(pd.read_csv(dest),data,rtol=1e-10,atol=1e-11,check_dtype=False)
        print(fn,len(data))
    d=tables['limits'];d['new']=d['pair']>d.occupancy
    print(d.groupby('panel')[['empty','occupancy','pair','new']].sum())
    print(d.groupby(['panel','file'])[['occupancy','pair','new']].max().groupby('panel').sum())
