"""Conservative assay intersection. Each unique exact name enters at most once."""
import numpy as np,pandas as pd
from profiles import I,R,split,branch,output,summary
def main():
    cells=pd.read_csv(I/'RNA_cells.csv.gz')
    genes=pd.read_csv(I/'RNA_genes.csv')
    z=pd.read_csv(I/'RNA_counts.csv.gz')
    cells=cells[cells.lineage.isin(pd.read_csv(R/'rna_mapping.csv').query('literal').label)]
    n=cells.lineage.value_counts()
    d=z.merge(cells[['lineage','index1']],left_on='cell',right_on='index1').groupby(['gene','lineage']).size().unstack().fillna(0)
    genes=genes.set_index(genes.gene_short_name.str.upper()).index1
    d=d.reindex(genes.to_numpy()).fillna(0)
    rows=[]
    for name,t in pd.read_csv(I/'reporter_landmarks.csv.gz').groupby('file'):
        gene=name.split('_')[0];x,y,p=split(t)
        det=d.loc[genes[gene]].reindex(y.index).fillna(0)
        count=n.reindex(y.index).fillna(0)
        for floor in [0.05,0.1,0.2]:
            yes=((det>=3)&(count>=10)&(det>=count*floor)&(y.adjusted==1)).astype(int).to_numpy()
            root=x.adjusted.to_numpy()
            h=summary(root,yes,p)
            dom=np.array([branch(s) for s in x.index])
            constrained=0
            for b in sorted(set(dom)):
                mask=dom==b
                if not mask[p].any():continue
                constrained+=summary(root[mask],yes[mask[p]],(np.cumsum(mask)-1)[p[mask[p]]])['G']
            rows.append(dict(file=name,gene=gene,rate=floor,branches_G=constrained,**{k:h[k] for k in ['R','B','H','G','L1','T']}))
    v=pd.DataFrame(rows)
    output(v,'rna_supported')
    for f,g in v.query("R>0").groupby('rate'):
        print(f,g[['B','G','H','L1','branches_G','T']].sum().to_dict(),sum(g.G>0),sum(g.branches_G>0),sum(g.G>g.H))
        if f==.1:print(g[(g.G>g.H)|g.gene.isin(['PAL-1','DVE-1','TLP-1'])].to_string(index=False))
if __name__=='__main__':main()
