"""Recalculate anonymized saturation, grouping and family occupancy from EPIC landmark values."""
from pathlib import Path
from pandas.testing import assert_frame_equal
import tempfile
import argparse
import numpy as np
import pandas as pd
P=Path(__file__).resolve().parent
DEFS={'primary':('local9',2000,.10),'low':('local9',1500,.10),'high':('local9',2500,.10),
      'strong':('local9',5000,.10),'fixed':('local9',2000,0.),
      'short':('local3',2000,.10),'single':('local1',2000,.10),
      'blot':('blot9',2000,.10),'global':('global9',2000,.10),'cross':('cross9',2000,.10)}
def inputs(ma):
    roster=pd.read_csv(ma)
    strains=set(roster.file.str.replace('.csv','',regex=False).str.rsplit('_',n=1).str[-1].str.upper())
    genes=set(roster.loc[roster.role=='evaluation','gene'].str.upper())
    meta=pd.read_csv(P/'epic_metadata.csv',keep_default_na=False)
    meta['ma_strain']=meta.strain.str.upper().isin(strains)
    meta['ma_gene']=meta.gene.str.upper().isin(genes)
    meta['cohort']='other'
    q=meta.strain.str.fullmatch(r'RW[0-9]+') & ~meta.ma_strain & (meta.treatment=='None') & (meta.construct=='Promoter Fusion') & (meta.gene!='') & ~meta.file.str.contains('AF16',case=False)
    meta.loc[q,'cohort']='promoter'
    meta.loc[meta.gene.eq('NO-RFP-CONTROL'),'cohort']='noRFP'
    meta.loc[meta.gene.eq('NO-GFP-CONTROL'),'cohort']='noGFP'
    assert not meta.file.duplicated().any()
    return meta
def measure(values,names):
    x=values[values.side=='x'].reset_index(drop=True)
    y=values[values.side=='y'].reset_index(drop=True)
    pos={c:i for i,c in enumerate(x.cell)}
    ix=np.array([pos[v] for v in y.founder])
    n,m=len(x),len(y)
    sizes=np.bincount(ix,minlength=n)
    maxcap=np.r_[0,np.cumsum(np.sort(sizes)[::-1])]
    records=[];fam=[];distribution=[]
    for view,(signal,base,rate) in DEFS.items():
        threshold=max(base,rate*values[signal].max())
        a=x[signal].to_numpy()>threshold
        b=y[signal].to_numpy()>threshold
        R=int(a.sum()); B=int(b.sum())
        target=np.bincount(ix[b],minlength=n)
        A=int((target>0).sum())
        H=max(0,B-int(maxcap[R])); G=B-int(np.sort(target)[::-1][:R].sum())
        L1=max(0,A-R)
        T=int((b & ~a[ix]).sum())
        layer=[max(0,int((target>=i).sum())-R) for i in range(1,int(max(sizes))+1)]
        assert sum(layer)==G
        mixed=(target>0)&(target<sizes)
        mixed_min=max(0,int(mixed.sum())-R)
        linked_families=int(((target>0)&~a).sum())
        linked_mixed=int((mixed&~a).sum())
        assert mixed_min<=linked_mixed<=linked_families<=T and L1<=linked_families
        assert 0<=max(H,L1)<=G<=T<=B
        assert T==int(target[~a].sum())
        support=B if R==0 else 0
        records.append(names|dict(view=view,cut=threshold,n=n,m=m,R=R,B=B,A=A,H=H,L1=L1,G=G,T=T,
                                  support=support,increment=G-H,above_both=G-max(H,L1),
                                  extra=int(H==0 and G>0),active_extra=int(H==0 and G>0 and R>0),
                                  higher=int(G>max(H,L1)),new5=int(H<=m//20<G),
                                  L2=(layer+[0])[1],L3=(layer+[0,0])[2],mixed=int(mixed.sum()),mixed_min=mixed_min,
                                  linked_families=linked_families,linked_mixed=linked_mixed,named=max(0,B-int(sizes[a].sum())),
                                  robust_G=max(0,B-int(np.sort(target)[::-1][:R+1].sum())-m//100)))
        if view=='primary':
            for i,c in enumerate(x.cell):
                fam.append(names|dict(founder=c,x=int(a[i]),size=sizes[i],positives=target[i],linked_gains=target[i]*int(not a[i]),positive_names=' '.join(y.cell.to_numpy()[b & (ix==i)])))
            for domain in ['ABal','ABar','ABpl','ABpr','MS','E','C','D','Z']:
                d=y.cell.str.startswith(domain).to_numpy()
                if not d.any():continue
                distribution.append(names|dict(domain=domain,total=d.sum(),positive=b[d].sum(),linked_gains=(b[d]&~a[ix[d]]).sum()))
    return records,fam,distribution
def calc(m,output):
    vals=pd.read_csv(P/'epic_landmarks.csv.gz')
    coverage=pd.read_csv(P/'epic_coverage.csv')
    coverage=coverage.merge(m,on='file',validate='many_to_one')
    coverage.to_csv(output/'epic_roster.csv',index=False)
    assert len(m)==260 and len(coverage)==520
    assert not m.loc[m.cohort.eq('promoter'),'ma_strain'].any()
    complete=coverage[coverage.status.eq('complete')]
    assert set(zip(complete.file,complete.level))==set(zip(vals.file,vals.level))
    meta=m.set_index('file').to_dict('index')
    records=[];fam=[];distribution=[]
    for (file,level),df in vals.groupby(['file','level'],sort=True):
        info=meta[file]
        header={'file':file,'level':level}|{k:info[k] for k in ['gene','strain','cohort','ma_gene']}
        r,f,d=measure(df,header)
        records.extend(r);fam.extend(f);distribution.extend(d)
        if info['cohort']=='promoter':
            assert r[0]['m']==sum(z['total'] for z in d)
            assert r[0]['T']==sum(z['linked_gains'] for z in d)
    pd.DataFrame(fam).to_csv(output/'epic_families.csv.gz',index=False)
    pd.DataFrame(distribution).to_csv(output/'epic_domains.csv',index=False)
    data=pd.DataFrame(records)
    data.to_csv(output/'epic_bounds.csv',index=False)
    p=data[data.cohort=='promoter']
    hlh=p[p.gene.eq('HLH-1')].copy()
    hlh.to_csv(output/'HLH1_series.csv',index=False)
    cells=vals.merge(hlh[hlh.view.eq('primary')][['file','level','strain','cut']],on=['file','level'],validate='many_to_one')
    cells['positive']=(cells.local9>cells.cut).astype(int)
    starts=cells[cells.side.eq('x')][['file','level','founder','positive']].rename(columns={'positive':'x'})
    trace=cells.merge(starts,on=['file','level','founder'],validate='many_to_one')
    trace['linked_gain']=((trace.positive==1)&(trace.x==0)).astype(int)
    trace.to_csv(output/'HLH1_cells.csv',index=False)
    ex=trace[trace.strain.eq('RW10112') & trace.level.eq(300) & trace.linked_gain.eq(1)]
    assert set(ex.founder)=={'Capa','Capp','Cppa','Cppp','Dap'} and len(ex)==9
    ma=P.parent/'atlas/inputs/reporter_landmarks.csv.gz'
    if ma.is_file():
        ma=pd.read_csv(ma)
        h=ma[(ma.file=='HLH-1_RW10481.csv') & (ma.side=='y') & (ma.adjusted==1)]
        assert len(h)==59 and [h.cell.str.startswith(k).sum() for k in ('MS','C','D')]==[27,16,16]
    
    q=p[p.ma_gene]
    first=p.sort_values('file').drop_duplicates(['level','view','gene'])
    summary=[]
    for cohort,frame in [('all_promoter',p),('nonzero_R',p[p.R>0]),('gene_overlap',q),('one_per_gene',first),('noRFP',data[data.cohort=='noRFP'])]:
        for (l,v),d in frame.groupby(['level','view']):
            totals={k:int(d[k].sum()) for k in ['n','m','R','A','B','support','H','L1','G','T','increment','above_both','extra','higher','new5','L2','L3','mixed_min','linked_families','linked_mixed','robust_G']}
            summary.append(dict(cohort=cohort,level=l,view=v,series=len(d),genes=d.gene.nunique(),strains=d.strain.nunique(),
                           exact_families=int((d.L1==d.linked_families).sum()),exact_G=int((d.G==d['T']).sum()),nonzero_R=int((d.R>0).sum()),changed=int((d.increment>0).sum()),pos=int((d.G>0).sum()),cross5=int((d.G>d.m//20).sum()),
                           h5=int((d.H>d.m//20).sum()),captures=int((d.extra.eq(1)&d.L1.gt(0)).sum()))|totals)
    s=pd.DataFrame(summary)
    s.to_csv(output/'epic_summary.csv',index=False)
    a=s[s.view.eq('primary') & s.level.eq(300)].set_index('cohort')
    assert list(a.loc['all_promoter',['series','strains','genes','m','H','G','T']])==[187,154,112,56963,13110,13326,14014]
    assert list(a.loc['nonzero_R',['series','changed','extra','L1','linked_families','exact_families']])==[64,24,8,1945,1953,59]
    assert list(a.loc['noRFP',['series','n','m','R','B']])==[7,702,2111,0,0]
    print('EPIC 100-to-300: 187 promoter series, 56,963 cells, H 13110, G 13326, T 14014. 7 red-negative controls: no positives.')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--ma',type=Path,default=P.parent/'atlas/inputs/series.csv')
    ap.add_argument('--write',action='store_true',help='Refresh all derived tables. Default: recalculate and compare in a temporary directory.')
    args=ap.parse_args()
    with tempfile.TemporaryDirectory() as td:
        output=P if args.write else Path(td)
        calc(inputs(args.ma),output)
        if not args.write:
            for file in sorted(output.iterdir()):
                a,b=[pd.read_csv(f,keep_default_na=False,low_memory=False) for f in [file,P/file.name]]
                assert_frame_equal(a,b,rtol=1e-12,atol=1e-12,check_dtype=False)
                print('Verified',file.name,len(a))
