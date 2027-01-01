"""Cross-modal comparison at the level of distinct embryo lineage annotations."""
import re
import numpy as np,pandas as pd
from scipy.stats import rankdata
from profiles import I,R,split,branch,output
def main():
    c=pd.read_csv(I/'RNA_cells.csv.gz')
    g=pd.read_csv(I/'RNA_genes.csv')
    z=pd.read_csv(I/'RNA_counts.csv.gz')
    labels,idx=np.unique(c.lineage,return_inverse=True)
    depths=np.bincount(idx,weights=c.matrix_umi)
    ns=np.bincount(idx)
    gi=pd.Index(g.index1).get_indexer(z.gene)
    ci=pd.Index(c.index1).get_indexer(z.cell)
    assert min(gi)>=0 and min(ci)>=0 and min(depths)>0
    counts=np.zeros((len(labels),len(g)),np.int64)
    det=np.zeros_like(counts)
    np.add.at(counts,(idx[ci],gi),z.umi)
    np.add.at(det,(idx[ci],gi),1)
    mat=counts/depths[:,None]*1e6
    rate=det/ns[:,None]
    genes=g.gene_short_name.str.upper().tolist()
    universe=(I/'cell_names.txt').read_text().splitlines()
    cells=[];bran=[];literal=[]
    for u in labels:
        match=[set(filter(re.compile(re.escape(t).replace('x','[aplrdv]')).fullmatch,universe)) for t in u.split('/')]
        allcells=sorted(set.union(*match)) if all(match) else []
        br=set(map(branch,allcells))
        cells.append(allcells)
        bran.append(next(iter(br)) if len(br)==1 else '')
        literal.append(len(allcells)==1 and allcells[0]==u)
    literal=np.array(literal)
    bran=np.array(bran)
    output(pd.DataFrame(dict(label=labels,cells=ns,library=depths,matches=[' '.join(s) for s in cells],literal=literal,branch=bran)),'rna_mapping')
    cases=[];records=[];arrays={}
    def evaluate(name,gene,f,ix,y,mode,values):
        P=int(y.sum());Q=len(y)-P
        if min(P,Q)<3:return
        auc=(rankdata(values[ix],axis=0)[y==1].sum(axis=0)-P*(P+1)/2)/(P*Q)
        j=genes.index(gene)
        arrays.setdefault(mode,[]).append((gene,auc))
        cases.append(dict(file=name,gene=gene,R=f,mode=mode,positive=P,negative=Q,auc=auc[j],other=np.delete(auc,j).mean(),
            higher=(auc>auc[j]).sum(),ties=(auc==auc[j]).sum(),gene_pooled_gain=values[ix[y==1],j].mean(),gene_pooled_stable=values[ix[y==0],j].mean()))
    names=pd.read_csv(I/'reporter_landmarks.csv.gz')
    for name,d in names.groupby('file'):
        x,y,p=split(d);gene=name.split('_')[0];j=genes.index(gene)
        ix=[];call=[];f=int(x.adjusted.sum())
        groups=dict(zip(y.index,np.where(x.adjusted.to_numpy()[p]==0,y.adjusted.to_numpy(),-1)))
        for h,l in enumerate(cells):
            if not l or ns[h]<10:continue
            calls={groups.get(t,-1) for t in l}
            if len(calls)!=1 or min(calls)<0:continue
            b=min(calls)
            ix.append(h);call.append(b)
            records.append(dict(file=name,label=labels[h],branch=bran[h],literal=literal[h],positive=b,n=ns[h],depth=depths[h],umi=counts[h,j],detected=det[h,j],cpm=mat[h,j]))
        ix=np.array(ix,dtype=int);call=np.array(call)
        evaluate(name,gene,f,ix,call,'main',mat)
        evaluate(name,gene,f,ix,call,'detection',rate)
        for m,k in [('literal',literal[ix]),('depth50',ns[ix]>=50)]:
            evaluate(name,gene,f,ix[k],call[k],m,mat)
        if f>0:evaluate(name,gene,f,ix,call,'positive_start',mat)
        fam=y.founder.to_dict()
        def unique_parent(h):
            a={fam[u] for u in cells[h]}
            return a.pop() if len(a)==1 else ''
        kin=np.array([unique_parent(h) for h in ix])
        for mode,key,minpairs in [('within_branch',bran[ix],9),('within_family',kin,3),('family_literal',np.where(literal[ix],kin,''),3),('family_positive_start',kin,3)]:
            if mode=='family_positive_start' and f==0:continue
            if min(call.sum(),len(call)-call.sum())>=3:
                a=np.zeros(len(g));pairs=0
                for dom in sorted(set(key)-{''}):
                    keep=key==dom;yy=call[keep];r=sum(yy);s=len(yy)-r
                    if not r*s:continue
                    a+=rankdata(mat[ix[keep]],axis=0)[yy==1].sum(axis=0)-r*(r+1)/2
                    pairs+=r*s
                if pairs>=minpairs:
                    a/=pairs
                    arrays.setdefault(mode,[]).append((gene,a))
                    cases.append(dict(file=name,gene=gene,R=f,mode=mode,pairs=pairs,auc=a[j],other=np.delete(a,j).mean()))
    output(pd.DataFrame(records),'rna_labels')
    output(pd.DataFrame(cases),'rna_profiles')
    sums=[];individual=[]
    for mode,rows in arrays.items():
        rng=np.random.default_rng(514903)
        groups=sorted(set(t[0] for t in rows))
        a=np.array([np.mean([v for u,v in rows if u==gene],axis=0) for gene in groups])
        j=np.array([genes.index(u) for u in groups]);i=np.arange(len(groups));v=a[i,j]
        off=(a.sum(axis=1)-v)/(len(genes)-1)
        for k,u in enumerate(groups):individual.append(dict(mode=mode,gene=u,auc=v[k],other=off[k]))
        perm=np.array([a[i,rng.permutation(j)].mean() for _ in range(9999)])
        boot=v[rng.integers(0,len(v),size=(9999,len(v)))].mean(axis=1)
        sums.append(dict(mode=mode,profiles=len(rows),genes=len(v),above=sum(v>.5),ties=sum(v==.5),mean=v.mean(),median=np.median(v),other=off.mean(),bootlow=np.quantile(boot,.025),boothigh=np.quantile(boot,.975),permmean=perm.mean(),perm975=np.quantile(perm,.975),ge=sum(perm>=v.mean())))
    output(pd.DataFrame(individual),'rna_genes')
    output(pd.DataFrame(sums),'rna_summary')
    print(pd.DataFrame(sums).to_string())
    print(pd.DataFrame(cases).query('mode=="main" and gene in ["PAL-1","DVE-1","REF-2","TLP-1","HLH-1","HLH-2","PHA-4"]').to_string())
if __name__=='__main__': main()

