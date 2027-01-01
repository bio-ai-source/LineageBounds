"""Reanalyse distributed landmarks without using recorded links to optimize."""
from pathlib import Path
import pandas as pd,numpy as np,sys
from summary import compare
from joint import describe
frontiers=[]
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'atlas'))
from profiles import split,branch

def reporter():
    data=pd.read_csv(root/'atlas/inputs/reporter_landmarks.csv.gz')
    rows=[]
    for name,df in data.groupby('file'):
        x,y,p=split(df);n=len(x)
        b=np.array([branch(a) for a in y.index])
        for v in data.columns[5:]:
            a=x[v].to_numpy();z=y[v].to_numpy();r=int(sum(a!=0))
            for frame,keep in [('all',np.ones(len(y),bool)),('outside',~np.isin(b,['E','germline']))]:
                s=np.bincount(p[keep],minlength=n)
                t=np.bincount(p[keep&(z==1)],minlength=n)
                m=int(sum(s));me=int(sum(b=='E'));u=int(sum((b=='E')&(z!=0)))
                k=m//20 if frame=='all' else (m*(me+20*u))//(20*me)
                extra={}
                if frame=='all':
                    neg=np.bincount(p[z==0],minlength=n)
                    extra,c=describe(s,t,neg,a)
                    frontiers.extend(dict(panel='protein',file=name,view=v,mixed=j,minimum=y) for j,y in c.items())
                rows.append(dict(**extra,file=name,gene=name.split('_')[0],view=v,frame=frame,m=m,mE=me,Emax=u,
                    T=sum(t[a==0]),named=max(0,sum(t)-sum(s[a!=0])),**compare(s,t,r,k)))
    return pd.DataFrame(rows)

def promoter():
    f=pd.read_csv(root/'epic/epic_families.csv.gz').query("level==300 and cohort=='promoter'")
    rec=[]
    for name,q in f.groupby('file'):
        m=int(q['size'].sum())
        extra,c=describe(q['size'],q.positives,q['size']-q.positives,q.x)
        frontiers.extend(dict(panel='promoter',file=name,view='primary',mixed=j,minimum=y) for j,y in c.items())
        rec.append(dict(**extra,file=name,gene=q.gene.iloc[0],strain=q.strain.iloc[0],m=m,T=q.linked_gains.sum(),
                   **compare(q['size'],q.positives,int(sum(q.x!=0)),m//20)))
    return pd.DataFrame(rec)

def report(q):
    cols=['H','L1','HA','pair','joint','G','T']
    d=q[q.R>0]
    print('Records',len(q),len(d),'R>0')
    print(d[cols].sum(),d[cols].gt(d.K,axis=0).sum())
    print('Extra over HA, joint',sum(d.G>d.HA),sum(d.G>d.joint))
    print(d[(d.joint<=d.K)&(d.G>d.K)][['file',*cols,'K']].to_string(index=False))
    print(d[d.gene.isin(['HLH-2','LAG-1','ZTF-6','PAL-1','CND-1','HLH-1'])][['file','Cplus',*cols,'K','cap8','spec0']].to_string(index=False))

if __name__=='__main__':
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'results'
    out.mkdir(exist_ok=True,parents=True)
    b=reporter()
    b.to_csv(out/'protein.csv',index=False)
    for _,q in b.query('view=="adjusted"').groupby('frame'):report(q)
    a=promoter()
    a.to_csv(out/'promoter.csv',index=False)
    report(a)
    pd.DataFrame(frontiers).to_csv(out/'frontiers.csv',index=False)
    for t in [b.query('frame=="all" and view=="adjusted"'),a]:
        z=t[t.R>0]
        print('Joint constraints',sum(z.at_min_gain>z.mixed),z[['G','mixed','at_min_gain','at_min_mixed','linked_mixed']].sum().to_dict())
        x=z[z.separate>=0]
        print('Complete endpoints',len(x),x[['separate','mixed','linked_mixed']].sum().to_dict())
    for k,tab in b.query('frame=="all" and R>0').groupby('view'):
        print(k,len(tab),sum(tab.at_min_gain>tab.mixed))
    for file in ['HLH-2_SYS1049.csv','PAL-1_RW10993.csv','ZTF-6_SYS464.csv']:
        print(b[(b.file==file)&(b.frame=='all')][['file','view','G','mixed','at_min_gain','at_min_mixed','linked_mixed','T']].to_string(index=False))
