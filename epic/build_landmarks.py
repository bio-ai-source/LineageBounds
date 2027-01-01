"""Reconstruct 100/300/350-cell reporter vectors independently from the EPIC bulk deposit."""
import csv, sys, io, hashlib, subprocess, zipfile, argparse
from collections import defaultdict
from pathlib import Path
from statistics import median
import pandas as pd
P=Path(__file__).resolve().parent
SHA='52015788daf133b320efb17b360aa93c988bfbd12b8d27ce3657cf989ca2d163'
URL='https://epic.gs.washington.edu/downloads/zipped_CD_Files.zip'
SPECIAL={'Z2':'P4','Z3':'P4','P4':'P3','D':'P3','P3':'P2','C':'P2','MS':'EMS','E':'EMS'}
def parent(c):
    return SPECIAL.get(c,c[:-1])
def parse(blob,file):
    dataset=defaultdict(dict)
    duplicate=set()
    for row in csv.reader(io.TextIOWrapper(blob)):
        if row[0]=='cellTime':continue
        _,c,t,_,gl,loc,bl,cross,*_=row
        t=int(t)
        if c in dataset[t]: duplicate.add(t)
        dataset[t][c]=tuple(map(int,(loc,bl,gl,cross)))
    nmax=max(map(len,dataset.values()))
    def anchor(level):
        return min((t for t in dataset if len(dataset[t])>=level),default=None)
    baseline=anchor(100)
    def back(t,c):
        if c in dataset.get(t-1,{}):return c
        q=parent(c)
        if q not in dataset.get(t-1,{}): raise ValueError('gap')
        return q
    def values(t,c):
        history=[]
        for n in range(9):
            if n: c=back(t,c); t-=1
            history.append(dataset[t][c])
        o={}
        for k,x in zip(['local','blot','global','cross'],zip(*history)):
            o[k+'9']=median(x)
            if k=='local':o['local3']=median(x[:3]);o['local1']=x[0]
        return o
    def ancestor(t,c):
        while t>baseline:
            c=back(t,c);t-=1
        return c
    res=[]; records=[]
    for level in [300,350]:
        terminal=anchor(level)
        head=dict(file=file,level=level,nmax=nmax,first=baseline,last=terminal)
        if terminal is None:records.append(head|{'status':'stage not reached'});continue
        if any(baseline-8<=t<=terminal for t in duplicate):
            records.append(head|{'status':'duplicate cell and frame'});continue
        if terminal-baseline<=8:
            records.append(head|{'status':'overlapping windows'});continue
        try:
            values_by_cell=[]
            for side,t in (('x',baseline),('y',terminal)):
                for c in sorted(dataset[t]):
                    a=ancestor(t,c)
                    if a not in dataset[baseline]:raise ValueError('founder absent')
                    row=dict(file=file,level=level,side=side,cell=c,founder=a,frame=t)
                    values_by_cell.append(row|values(t,c))
        except ValueError as e:
            records.append(head|{'status':str(e)});continue
        records.append(head|{'status':'complete'})
        res.extend(values_by_cell)
    return res,records
def main():
    a=argparse.ArgumentParser()
    a.add_argument('--archive',type=Path,default=P/'EPIC.zip')
    p=a.parse_args().archive
    if not p.is_file():subprocess.run(['curl','-fsSL','--retry','3',URL,'-o',str(p)],check=True)
    with p.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=SHA:raise ValueError('Check archive version')
    table=[];ledger=[]
    with zipfile.ZipFile(p) as z:
        for j,name in enumerate(sorted(z.namelist())):
            vals,stats=parse(z.open(name),name)
            table.extend(vals); ledger.extend(stats)
            if j%25==0: print(j,name,flush=True)
    pd.DataFrame(table).to_csv(P/'epic_landmarks.csv.gz',index=False)
    log=pd.DataFrame(ledger)
    log.to_csv(P/'epic_coverage.csv',index=False)
    print(log.groupby(['level','status']).size())
if __name__=='__main__':main()
