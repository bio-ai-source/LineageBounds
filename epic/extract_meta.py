"""Extract experimental metadata from the EPIC HTML catalog."""
import re,html,csv,zipfile,hashlib
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
def rows():
    for file in sorted(zipfile.ZipFile(P/'EPIC.zip').namelist()):
        name=file[2:-4]
        path=P/'meta'/(name+'.html')
        out=dict(file=file,url='https://epic.gs.washington.edu/expts/'+path.name)
        if not path.is_file(): yield out;continue
        raw=path.read_bytes()
        out['html_sha256']=hashlib.sha256(raw).hexdigest()
        s=raw.decode('latin-1').split('Experiment details:</span>')[-1]
        fields={}
        for row in re.findall('<tr[^>]*>(.*?)</tr>',s,flags=re.S|re.I):
            v=re.findall('<td[^>]*>(.*?)</td>',row,flags=re.S|re.I)
            if len(v)<2:continue
            k,b=[' '.join(html.unescape(re.sub('<[^>]*>','',w)).split()) for w in v[-2:]]
            fields[k]=b
        for k,b in [('Series','series'),('Gene Assayed','gene'),('Strain','strain'),('Type of Construct','construct'),('Treatments','treatment'),('Reporter Allele','reporter_allele'),('Edited Cells','edited_cells')]:
            out[b]=fields.get(k,'')
        out['gene']=out['gene'].upper()
        yield out
if __name__=='__main__':
    df=pd.DataFrame(rows()).fillna('')
    df.to_csv(P/'epic_metadata.csv',index=False)
    print('Unannotated',len(df[df.gene=='']), 'incorrect series',(df.file.str.slice(2,-4)!=df.series).sum())
    print(df.groupby(['treatment','construct'],dropna=False).size())
    print(df.loc[~df.strain.str.startswith('RW'),['file','gene','strain','construct']].to_string(index=False))
