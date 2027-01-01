"""Certified gains after allowing for omitted or split founders and false positive endpoints.

python atlas/allowances.py [OUTPUT]
Adding u to the number of possibly positive founders covers u omitted positive founders, u founders
falsely called negative or u families that carry two labels. False positive endpoints lower
the minimum by at most their number. Merged labels can only lower the minimum.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent/'transcriptome'))
from transcriptome import Atlas, gather, reporters


def main():
    units = {'protein': [], 'promoter': [], 'transcriptome': []}
    for panel, _, x, s, t, z, b in reporters(named=True):
        units[panel].append((int(x.sum()), int(s.sum()), t, int(t[~x].sum())))
    a = Atlas()
    X, Y = a.calls()
    T = gather(Y, a.link[a.read], len(a.x))
    keep = (X.sum(1) > 0) & (T.sum(1) > 0)
    units['transcriptome'] = [(int(x.sum()), len(a.y), t, int(t[~x].sum())) for x, t in zip(X[keep], T[keep])]
    rows = []
    for panel, items in units.items():
        for u in (0, 1, 2, 5):
            for rate in (0, .01, .02):
                low = [max(0, int(np.sort(t)[::-1][r+u:].sum())-int(rate*m)) for r, m, t, _ in items]
                full = sum(v[3] for v in items)
                rows.append(dict(panel=panel, units=len(items), founders=u, endpoint_rate=rate, certified=sum(low), recorded=full,
                                 share=sum(low)/full, positive=sum(v > 0 for v in low)))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    d = main()
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else BASE/'results'
    d.to_csv(out/'allowances.csv', index=False, float_format='%.10g')
    print(d.to_string(index=False))
