"""Exact family bounds and alternative landmark definitions."""
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
I=D/'inputs';R=D/'results'
R.mkdir(exist_ok=True)
def output(d,fn):
    d.to_csv(R/f'{fn}.csv',index=False,float_format='%.11g')
def split(d):
    a=d[d.side=='x'].set_index('cell')
    b=d[d.side=='y'].set_index('cell')
    return a,b,a.index.get_indexer(b.founder)
def summary(x,y,p):
    n,m=len(x),len(y)
    assert min(p)>=0
    r=int((x!=0).sum())
    B=int((y==1).sum())
    g=np.bincount(p,minlength=n)
    t=np.bincount(p[y==1],minlength=n)
    z=np.bincount(p[y==0],minlength=n)
    def excess(t,u=r):return int(sum(sorted(t,reverse=True)[u:]))
    h=max(0,B-sum(sorted(g,reverse=True)[:r]))
    G=excess(t)
    assert h<=G<=sum(t[x==0])
    l=[max(0,int(sum(t>=i))-r) for i in range(1,int(max(g))+1)]
    assert sum(l)==G
    mixed=(t>0)&(z>0)
    return dict(n=n,m=m,R=r,B=B,A=sum(t>0),H=h,G=G,T=sum(t[x==0]),named=max(0,B-g[x!=0].sum()),
       L1=l[0],L2=(l+[0])[1],L3=(l+[0,0])[2],linked_families=sum((t>0)&(x==0)),
       mixed=sum(mixed),mixed_min=max(0,sum(mixed)-r),linked_mixed=sum(mixed&(x==0)),
       robust_G=max(0,excess(t,r+1)-m//100),new5=20*h<=m<20*G,switch=h==0 and G>0,unclassified_start=sum(x<0),unclassified_end=sum(y<0))
def branch(s):
    if s.startswith('AB'):return s[:4]
    if s.startswith('MS'):return 'MS'
    if s[0] in 'CDE':return s[0]
    return 'germline'
def main():
    names=pd.read_csv(I/'reporter_landmarks.csv.gz')
    tables=[]; tree=[];blocks=[]
    for name,d in names.groupby('file'):
        x,y,p=split(d)
        for view in names.columns[5:]:
            a=x[view].to_numpy();b=y[view].to_numpy()
            h=summary(a,b,p)
            tables.append(dict(file=name,gene=name.split('_')[0],view=view,**h))
            if view!='adjusted':continue
            for j,cell in enumerate(x.index):
                children=y.index[(p==j)&(b==1)]
                tree.append(dict(file=name,branch=branch(cell),founder=cell,call=a[j],size=sum(p==j),positive=len(children),negative=sum((p==j)&(b==0)),positive_names=' '.join(children)))
            xs=np.array([branch(t) for t in x.index]);ys=np.array([branch(t) for t in y.index])
            assert all(xs[p]==ys)
            for dom in sorted(set(xs)):
                i=xs==dom;k=ys==dom
                if not k.sum():continue
                key=np.cumsum(i)-1
                blocks.append(dict(file=name,branch=dom,**summary(a[i],b[k],key[p[k]])))
    data=pd.DataFrame(tables)
    assert len(data)==2320
    out=data[data.view=='adjusted'].set_index('file').copy()
    a=data.groupby('file')
    for col in ['G','L1','mixed_min','switch','new5']:
        out[col+'_min_eight']=a[col].min()
    out['H_max_eight']=a.H.max()
    blocks=pd.DataFrame(blocks)
    for col in ['H','G','L1','mixed_min','T']:
        out['branches_'+col]=blocks.groupby('file')[col].sum()
        assert (out['branches_'+col]>=out[col]).all()
    assert (out.branches_T==out['T']).all()
    output(out.reset_index(),'profiles')
    output(data,'definitions')
    output(blocks,'branches')
    output(pd.DataFrame(tree),'family_map')
    print(data.groupby('view')[['G','H','T','L1','mixed_min','new5','switch']].sum())
    for label,u in [('all',out),('ambiguous',out[out.R>0]),('crossings',out[(out.R>0)&out.switch])]:
        print(label,len(u),'G>0',(u.G>0).sum(),'L1>=10',(u.L1>=10).sum(),'mixed',(u.mixed_min>0).sum(),'G by branches',u.branches_G.sum(),'restrictions improve',(u.branches_G>u.G).sum(),'switch_all_eight',u.switch_min_eight.sum())
    print(out.loc[out.gene.isin(['PAL-1','DVE-1','TLP-1','PHA-4','LAG-1','HLH-2'])].T.to_string())
if __name__=='__main__':main()

