"""Optional metadata refresh. Individual EPIC accession links, no HTML used for the estimates."""
from pathlib import Path
import subprocess,zipfile,concurrent.futures
P=Path(__file__).resolve().parent
(P/'meta').mkdir(exist_ok=True)
def one(f):
    outfile=P/'meta'/(f+'.html')
    if outfile.is_file() and outfile.stat().st_size>1900: return
    r=subprocess.run(['curl','--retry','1','-fsSL','--max-time','18','https://epic.gs.washington.edu/expts/'+f+'.html','-o',str(outfile)])
    print(f,r.returncode,flush=True)
with concurrent.futures.ThreadPoolExecutor(5) as pool:
    list(pool.map(one, [n[2:-4] for n in zipfile.ZipFile(P/'EPIC.zip').namelist()]))
