"""Joint-budget and pair-count comparisons at identical sampling costs."""
from study import *
from paired import testpair
def get():
    a=[];u=[]
    for panel,name,d,o in inputs():
        if name!='HLH-2_SYS1049.csv':continue
        z=(d.positive>0)&(d.negative>0)
        w=sorted(map(int,d.positive[z]));t=sorted(map(int,d.positive[~z]),reverse=True)
        for J in [10,12,15,18,20]:
            K=45;B=sum(t);rows=project(classes(100,40,w,B,J),B,K)
            power=pd.DataFrame(curves(100,40,w,t,J,K,[20]))
            vals=exact_tails(t,rows,B)
            power['hypergeom']=[vals[k][min(len(vals[k])-1,hg_cut(B,k,rows,K,20))]/comb(B,k) for k in power.k]
            power['J']=J
            power['K']=K
            assert (power.joint_power>=power.hypergeom).all()
            u.append(power)
            for k in [10,15,20,30,45,60,75]:
                c=testpair(52,B,t,rows,K,k)
                # The hypergeometric comparator needs only a cut. Its exact
                # alternative power is found from the sample statistic under t.
                crit=hg_cut(B,k,rows,K,20)
                a.append(dict(J=J,K=K,k=k,sampled_pair=c,hyper_cut=crit))
    return pd.DataFrame(a),pd.concat(u,ignore_index=True)
if __name__=='__main__':
    frame,all_designs=get()
    path=HERE/'pair_design.csv'
    if '--write' in sys.argv:frame.to_csv(path,index=False,float_format='%.13g')
    else:pd.testing.assert_frame_equal(pd.read_csv(path),frame,rtol=1e-10,atol=1e-11,check_dtype=False)
    path=HERE/'joint_designs.csv'
    if '--write' in sys.argv:all_designs.to_csv(path,index=False,float_format='%.13g')
    else:pd.testing.assert_frame_equal(pd.read_csv(path),all_designs,rtol=1e-10,atol=1e-11,check_dtype=False)
    print(frame.merge(all_designs,on=['J','K','k']).to_string(index=False))
