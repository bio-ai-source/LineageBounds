"""Compact inputs for two mammalian systems, taken from the released per-cell tables.

python build_cells.py ESC_LINKS ESC_SUMMARY HCT_PAIRS HCT_EXAMPLE

ESC_SUMMARY gives the number of founders and of founders with each NANOG call. It supplies the state of
the founders without imaged descendants, which are absent from the endpoint table.
"""
from pathlib import Path
import json
import sys
import numpy as np, pandas as pd

links, summary, pairs, example = sys.argv[1:5]
rows = []
d = pd.read_csv(links).query('view=="primary"')
totals = pd.read_csv(summary).query('view=="primary" and direction=="loss"').set_index(['experiment', 'condition'])
for (e, c), v in d.groupby(['experiment', 'condition'], sort=False):
    base = v.drop_duplicates('founder')
    assert (v.groupby('founder').baseline.nunique() == 1).all()
    rows += [dict(study='ES cells', field=e, arm=c, side='x', cell=int(r.founder), founder=int(r.founder), value=int(r.baseline)) for r in base.itertuples()]
    q = totals.loc[(e, c)]
    need = {1: int(q.source), -1: int(q.missing_start), 0: int(q.n-q.source-q.missing_start)}
    k = 1000
    for value, total in need.items():
        for _ in range(total-int((base.baseline == value).sum())):
            rows.append(dict(study='ES cells', field=e, arm=c, side='x', cell=k, founder=k, value=value))
            k += 1
    rows += [dict(study='ES cells', field=e, arm=c, side='y', cell=int(r.endpoint), founder=int(r.founder), value=int(r.final)) for r in v.itertuples()]
h = pd.read_csv(pairs).query('window=="97_193_strict"')
x = np.array(json.loads(Path(example).read_text())['founders'], float)
seen = h.drop_duplicates('founder')
left = list(x)
for v in seen.x:
    k = int(np.argmin(np.abs(np.array(left)-v)))
    assert abs(left[k]-v) < 1e-9*v
    left.pop(k)
assert len(x) == 277 and len(left) == 277-len(seen)
rows += [dict(study='HCT116', field='97-193', arm='cisplatin', side='x', cell=int(r.founder), founder=int(r.founder), value=r.x) for r in seen.itertuples()]
rows += [dict(study='HCT116', field='97-193', arm='cisplatin', side='x', cell=-1-i, founder=-1-i, value=v) for i, v in enumerate(sorted(left))]
rows += [dict(study='HCT116', field='97-193', arm='cisplatin', side='y', cell=int(r.endpoint), founder=int(r.founder), value=r.y) for r in h.itertuples()]
out = pd.DataFrame(rows)
print(out.groupby(['study', 'field', 'arm', 'side'], sort=False).size())
out.to_csv(Path(__file__).with_name('cells.csv.gz'), index=False, compression={'method': 'gzip', 'mtime': 0})
