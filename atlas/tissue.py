"""Screen for anatomically restricted reporter gains and check tissue expression."""
import numpy as np,pandas as pd
from profiles import I,R,output,split,branch
from scipy.stats import spearmanr
def contrasts():
    df=pd.read_csv(I/'reporter_landmarks.csv.gz')
    rows=[]
    for name,t in df.groupby('file'):
        x,y,p=split(t)
        d=np.array([branch(a) for a in x.index])
        for view in df.columns[5:]:
            X=x[view].to_numpy();Y=y[view].to_numpy()
            def count(keep):
                m=keep[p].sum()
                r=sum(X[keep]!=0)
                sz=np.bincount(p,minlength=len(d))[keep]
                z=np.bincount(p[Y==1],minlength=len(d))[keep]
                return m,r,sum(z),sum(sorted(z,reverse=True)[r:]),max(0,sum(z)-sum(sorted(sz,reverse=True)[:r])),sum(Y[keep[p]]<0),sum((X[p]==0)&(Y==1)&keep[p])
            a=count((d!='E')&(d!='germline'));b=count(d=='E')
            non=(d!='E')&(d!='germline')
            z=np.bincount(p[Y==1],minlength=len(d))[non];r=sum(X!=0)
            anon=sum(sorted(z,reverse=True)[r:])
            size=max(0,sum(z)-sum(sorted(np.bincount(p,minlength=len(d)),reverse=True)[:r]))
            rows.append(dict(g_anon=anon,h_anon=size,l_anon=max(0,sum(z>0)-r),global_R=r,contrast_size=size/a[0]-(b[2]+b[5])/b[0],contrast_local=a[3]/a[0]-(b[2]+b[5])/b[0],file=name,gene=name.split('_')[0],view=view,m_other=a[0],r_other=a[1],positive_other=a[2],g_other=a[3],h_other=a[4],unknown_other=a[5],linked_other=a[6],m_E=b[0],r_E=b[1],positive_E=b[2],g_E=b[3],unknown_E=b[5],linked_E=b[6],contrast=anon/a[0]-(b[2]+b[5])/b[0]))
    out=pd.DataFrame(rows)
    out['rank']=out.groupby('view').contrast.rank(method='min',ascending=False)
    output(out,'intestinal_screen')
    print(out[out.gene=='ZTF-6'].to_string(index=False))
    print(out.query('view=="adjusted"').nlargest(6,'contrast')[['gene','contrast','rank']])
    return out
def tissue(screen):
    c=pd.read_csv(I/'tissue_cells.csv.gz')
    g=pd.read_csv(I/'RNA_genes.csv')
    z=pd.read_csv(I/'tissue_counts.csv.gz')
    genes=g.gene_short_name.str.upper().tolist()
    j=genes.index('ZTF-6')
    v=np.zeros((len(c),len(g)),np.int32)
    i1=pd.Index(c.index1).get_indexer(z.cell);j1=pd.Index(g.index1).get_indexer(z.gene)
    assert min(i1)>=0 and min(j1)>=0
    np.add.at(v,(i1,j1),z.umi)
    c['bin']=(c['embryo.time']//60).astype(int)*60
    c['gut']=c['cell.type']=='Intestine'
    c['ztf']=v[:,j];c['pos']=v[:,j]>0
    tab=c.groupby(['batch','bin','gut']).agg(n=('index1','size'),umi=('matrix_umi','sum'),ztf=('ztf','sum'),pos=('pos','sum')).reset_index()
    output(tab,'tissue_bins')
    rows=[];weights=[];layers=[]
    for (batch,b),a in c.groupby(['batch','bin']):
        gp=a.index[a.gut];op=a.index[~a.gut]
        if len(gp)<10 or len(op)<10:continue
        def rate(ix):
            return v[ix].sum(0)*1e6/c.loc[ix,'matrix_umi'].sum()
        q,r=rate(gp),rate(op)
        layers.append([q,r]);weights.append(len(gp))
        rows.append(dict(batch=batch,minute=b,intestine=len(gp),others=len(op),intestinal_cpm=q[j],other_cpm=r[j],intestinal_pos=sum(v[gp,j]>0),other_pos=sum(v[op,j]>0)))
    tab=pd.DataFrame(rows)
    output(tab,'tissue_matches')
    a,b=np.average(layers,axis=0,weights=weights)
    comp=pd.DataFrame(dict(gene=genes,gut=a,others=b,log2_ratio=np.log2((b+1)/(a+1))))
    comp=comp.merge(screen.query('view=="adjusted"').groupby('gene').contrast.mean().reset_index(),how='left',on='gene',validate='1:1')
    # Contrast in terminal protein expression, which uses no lineage information.
    screen=screen.assign(terminal=screen.positive_other/screen.m_other-screen.positive_E/screen.m_E)
    comp=comp.merge(screen.query('view=="adjusted"').groupby('gene').terminal.mean().reset_index(),how='left',on='gene',validate='1:1')
    comp['n_higher']=(np.array(layers)[:,1,:]>np.array(layers)[:,0,:]).sum(axis=0)
    output(comp,'tissue_genes')
    z=comp.merge(screen.query('view=="adjusted" and contrast>0 and contrast_size<=0')[['gene','file']],on='gene')
    print(z.to_string(index=False))
    print('complete screen',screen[screen.gene=='HLH-2'].contrast.min(),screen.groupby('file').contrast.min().gt(0).sum())
    print('tissues',len(c),sum(c.gut),len(rows),tab.batch.nunique(),tab[['intestine','others','intestinal_pos','other_pos']].sum().to_dict(),sum(tab.other_cpm>tab.intestinal_cpm),comp.loc[j].to_dict())
    print('correlation with the certified contrast',spearmanr(comp.log2_ratio,comp.contrast).statistic,'and with the terminal contrast',spearmanr(comp.log2_ratio,comp.terminal).statistic)
    u=screen.query('view=="adjusted"')
    print('GT0',sum(u.contrast>0),sum(u.contrast_size>0),'improved',sum(u.contrast>u.contrast_size))
    print(u[(u.contrast>0)&(u.contrast_size<=0)][['gene','contrast','contrast_size']].to_string(index=False))
    print(comp.nlargest(6,'log2_ratio').to_string(index=False))
    print(tab.groupby('minute')[['intestine','others','intestinal_pos','other_pos']].sum())
if __name__=='__main__':tissue(contrasts())

