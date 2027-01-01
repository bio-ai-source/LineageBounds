"""Write the example records from the protein reporter tables."""
from pathlib import Path
import json
import pandas as pd

HERE = Path(__file__).resolve().parent
NOTES = {'PAL-1': 'PAL-1_RW10993.csv', 'HLH-2': 'HLH-2_SYS1049.csv', 'ALR-1': 'ALR-1_RW10757.csv'}

d = pd.read_csv(HERE.parent/'atlas/results/family_map.csv')
for name, file in NOTES.items():
    f = d[d.file == file]
    r = f[f['size'] > 0]
    out = dict(source=file, N=len(f), R=int((f.call != 0).sum()),
               families=r[['size', 'positive', 'negative']].to_numpy().tolist(), branch=r.branch.tolist(),
               founders={b: [len(v), int((v.call != 0).sum())] for b, v in f.groupby('branch', sort=False)})
    text = json.dumps(out)
    for k in ('"N"', '"R"', '"families"', '"branch"', '"founders"'):
        text = text.replace(', '+k, ',\n '+k)
    (HERE/(name+'.json')).write_text(text+'\n')
