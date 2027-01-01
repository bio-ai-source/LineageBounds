"""Derive the released measurement tables from the public protein and RNA deposits.

python atlas/rebuild_inputs.py RAW_DIRECTORY [OUTPUT]
Missing files are downloaded to RAW_DIRECTORY and verified by their SHA-256 digests.
"""
import sys,hashlib,gzip,os,zipfile,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
D=Path(__file__).resolve().parent
from landmarks import CALIBRATION,landmarks,onsets
RAW=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else D/'raw'
RAW.mkdir(exist_ok=True,parents=True)
OUT=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else D/'inputs'
OUT.mkdir(exist_ok=True)
geo='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126954/suppl/GSE126954_'
files={
'ma.zip':('https://zenodo.org/records/4737593/files/Time_series_expression_dataset.zip?download=1','9f7f9ffbf99fafecfcc43c4fc1a097ffede75b255ef7d838eb02e320cfc746af'),
'cell_annotation.csv.gz':(geo+'cell_annotation.csv.gz','9e4b1e7ca80b903bb06f0cc764790dd9845b91e923b38d6a47ca1b31b4fe30e9'),
'gene_annotation.csv.gz':(geo+'gene_annotation.csv.gz','c258ebe332000f14b47937ee5eabd59463fb3b4759fce4c87a1bbe75f2396ef5'),
'gene_by_cell_count_matrix.txt.gz':(geo+'gene_by_cell_count_matrix.txt.gz','84bef5c0e6a7f0f00cd240617dcf1c2ca9f0b2a6fcada91292ce172410eb902e')}
def fetch(name):
    path=RAW/name
    url,h=files[name]
    if not path.exists():subprocess.run(['curl','-fLsS','--retry','3',url,'-o',str(path)],check=True)
    with path.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=h:raise ValueError('Unexpected file '+name)
    return path

def rna():
    cells=pd.read_csv(fetch('cell_annotation.csv.gz'),low_memory=False)
    genes=pd.read_csv(fetch('gene_annotation.csv.gz'))
    atlas=pd.read_csv(OUT/'series.csv')
    wanted=set(atlas.loc[atlas.role=='evaluation','gene'].str.lower())
    keep=genes.gene_short_name.str.lower().isin(wanted)
    assert not genes.gene_short_name[keep].str.lower().duplicated().any()
    ids=np.zeros(len(genes)+1,dtype=bool);ids[1:]=keep
    data=[];total=0; umi=np.zeros(len(cells),np.int64)
    with gzip.open(fetch('gene_by_cell_count_matrix.txt.gz')) as f:
        assert f.readline().startswith(b'%%MatrixMarket')
        nr,nc,nnz=map(int,f.readline().split())
        assert nr==len(genes) and nc==len(cells)
        while True:
            a=f.read(8*1024*1024)
            if not a:break
            a+=f.readline()
            t=np.fromstring(a,dtype=np.int32,sep=' ').reshape((-1,3))
            total+=len(t)
            umi+=np.bincount(t[:,1]-1,weights=t[:,2],minlength=nc).astype(np.int64)
            data.append(t[ids[t[:,0]]&(t[:,2]>0)])
    assert total==nnz
    x=np.vstack(data)
    c=cells.loc[cells.passed_initial_QC_or_later_whitelisted & cells.lineage.notna(),['cell','batch','lineage','n.umi','cell.type','embryo.time']].copy()
    c['matrix_umi']=umi[c.index]
    c['index1']=c.index+1
    assert len(c)==47798
    c.to_csv(OUT/'RNA_cells.csv.gz',index=False)
    genes['index1']=genes.index+1
    genes.loc[keep,['index1','id','gene_short_name']].to_csv(OUT/'RNA_genes.csv',index=False)
    z=pd.DataFrame(x,columns=['gene','cell','umi'])
    z[z.cell.isin(c.index1)].to_csv(OUT/'RNA_counts.csv.gz',index=False)
    # Separate cell-type comparison without lineage matching. Keep counts for every assayed TF.
    used=cells.passed_initial_QC_or_later_whitelisted & cells['cell.type'].notna()
    s=cells.loc[used,['batch','cell.type','embryo.time']].copy()
    s['index1']=s.index+1
    s['matrix_umi']=umi[s.index]
    s.to_csv(OUT/'tissue_cells.csv.gz',index=False)
    z[z.cell.isin(s.index1)].to_csv(OUT/'tissue_counts.csv.gz',index=False)
    print('GEO',nr,nc,total,'cells QC',cells.passed_initial_QC_or_later_whitelisted.sum(),'annotated',len(c),'genes',keep.sum(),'unmapped',sorted(wanted-set(genes.gene_short_name[keep].str.lower())),flush=True)

def ma():
    tables=[];names=set();series=[];starts=[]
    with zipfile.ZipFile(fetch('ma.zip')) as z:
        for j,name in enumerate(sorted(z.namelist())):
            t=pd.read_csv(z.open(name))
            names.update(t['Cell-name'])
            d=landmarks(name,t)
            x,y=d[d.side=='x'],d[d.side=='y']
            role='calibration' if name==CALIBRATION else 'evaluation'
            series.append(dict(file=name,gene=name.split('_')[0],role=role,founders=len(x),endpoints=len(y),
                               first_frame=x.frame.iloc[0],second_frame=y.frame.iloc[0]))
            if role=='evaluation':
                tables.append(d)
                starts.append(onsets(t,d))
            if j%50==0:print('Protein series',j,flush=True)
    pd.DataFrame(series).to_csv(OUT/'series.csv',index=False)
    pd.concat(tables,ignore_index=True).to_csv(OUT/'reporter_landmarks.csv.gz',index=False)
    pd.concat(starts,ignore_index=True).to_csv(OUT/'onsets.csv.gz',index=False)
    (OUT/'cell_names.txt').write_text('\n'.join(sorted(names))+'\n')

if __name__=='__main__':
    ma()
    rna()
