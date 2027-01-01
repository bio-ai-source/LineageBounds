"""New commitments in barcoded hematopoietic progenitors whose states at day 2 are mostly unknown.

python -B barcoding/barcoding.py [--write]
Clones of GSE140802 (in vitro) were sequenced in part at day 2 and again at day 6. A founder is
the part of a clone that was returned to culture at day 2. It is positive for a cell type if it
contained a cell of this type. A gain is a day-6 cell of the type in a clone whose founder was
negative. The number R of positive founders is unknown and is therefore varied. The share of
clones with a sequenced cell of the type at day 2 indicates its magnitude.

curves.csv   minima for every R up to 30% of the clones
summary.csv  minima and smallest e-value if the share of positive founders is three times the
             share observed among the clones sequenced at day 2 (day2_share). both_share is the
             share observed among the clones sequenced at both days. required_share is the share
             of clones that must have contained the type at day 2 if no gain occurred
populations.csv  the same minima within each starting population (LSK, Sca1 positive; LK, Sca1
             negative), each with three times its own day-2 share. Clones whose barcode occurs
             in both populations are allowed to be positive without limit
"""
from functools import lru_cache
from pathlib import Path
import argparse
import math
import numpy as np
import pandas as pd
from scipy.special import gammaln

HERE = Path(__file__).resolve().parent
TYPES = {'Neutrophil': 'neutrophil', 'Monocyte': 'monocyte', 'Baso': 'basophil', 'Mast': 'mast cell', 'Meg': 'megakaryocyte', 'Erythroid': 'erythroid cell'}
FACTOR = 3


def logcomb(n, k):
    return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)


@lru_cache(None)
def series(a, d):
    """Coefficients of ((1+z)^d+1+z^d)^a (weight 2)."""
    if a == 0:
        return (1,)
    unit = [math.comb(d, i)+(i == 0)+(i == d) for i in range(d+1)]
    old, out = series(a-1, d), [0]*(1+a*d)
    for j, v in enumerate(old):
        for i, u in enumerate(unit):
            out[i+j] += u*v
    return tuple(out)


def block(t, d):
    """Smallest log e-value for each number of negative founders among clones with d cells."""
    n = len(t)
    if d < 2:  # A clone with one cell is never mixed.
        return np.zeros(n+1)
    top = int(sum(t))
    most = np.full((n+1, top+1), -1, np.int32)
    most[0, 0] = 0
    for i, v in enumerate(sorted(t)):
        old = most[:i+1, :top+1-v]
        most[1:i+2, v:] = np.maximum(most[1:i+2, v:], np.where(old >= 0, old+(0 < v < d), -1))
    out = np.zeros(n+1)
    for a in range(1, n+1):
        p = np.flatnonzero(most[a] >= 0)
        c = series(a, d)
        out[a] = (a*math.log(2)-most[a, p]*math.log(2)+logcomb(a*d, p)-np.array([math.log(c[q]) for q in p])).min()
    return out


def merge(u, v):
    out = np.full(len(u)+len(v)-1, np.inf)
    for i, x in enumerate(u):
        out[i:i+len(v)] = np.minimum(out[i:i+len(v)], x+v)
    return out


def evidence(q, positive_founders):
    """Log10 of the smallest e-value over all placements of the negative founders."""
    total = np.zeros(1)
    for (_, d), g in q.groupby(['population', 'size']):
        total = merge(total, block(g.positive.tolist(), int(d)))
    return total[len(q)-positive_founders]/math.log(10)


def main():
    d = pd.read_csv(HERE/'clones.csv.gz')
    end, start = d[d.day == 6], d[d.day == 2]
    clones = end.groupby('clone').agg(population=('population', 'first'), size=('cells', 'sum')).reset_index()
    seen = set(start.clone)
    curves, summary = [], []
    for name, label in TYPES.items():
        q = clones.copy()
        q['positive'] = q.clone.map(end[end.type == name].set_index('clone').cells).fillna(0).astype(int)
        early = set(start[start.type == name].clone)
        t, s = np.sort(q.positive)[::-1], np.sort(q['size'])[::-1]
        N, P, A = len(q), int(t.sum()), int((t > 0).sum())
        T, S = np.r_[0, np.cumsum(t)], np.r_[0, np.cumsum(s)]
        for R in range(3*N//10+1):
            curves.append(dict(type=label, R=R, share=R/N, sizes=max(0, P-int(S[R])), families=P-int(T[R]), clones=max(0, A-R), positive=P))
        observed = len(early)/len(seen)
        R = math.ceil(FACTOR*observed*N)
        both = q[q.clone.isin(seen)]
        mixed = int(((q.positive > 0) & (q.positive < q['size'])).sum())
        summary.append(dict(type=label, clones=N, cells=int(s.sum()), positive=P, positive_clones=A, day2_clones=len(seen), day2_positive=len(early), day2_share=observed,
                            both_share=both.clone.isin(early).mean(), required_share=A/N,
                            R=R, sizes=max(0, P-int(S[R])), occupied=max(max(0, P-int(S[R])), A-R), families=P-int(T[R]), contributing=max(0, A-R), mixed_minimum=max(0, mixed-R),
                            log10_evidence=evidence(q, R), relatives=len(both), relatives_positive=int(both.positive.sum()),
                            relatives_new=int(both[~both.clone.isin(early)].positive.sum())))
    # The starting population is known for founders and clones, like a lineage branch.
    populations = []
    for name, label in TYPES.items():
        q = clones.copy()
        q['positive'] = q.clone.map(end[end.type == name].set_index('clone').cells).fillna(0).astype(int)
        for pop in ('LSK', 'LK', 'both'):
            u, early = q[q.population == pop], start[start.population == pop]
            t = np.sort(u.positive)[::-1]
            n2, p2 = early.clone.nunique(), early[early.type == name].clone.nunique()
            R = len(u) if pop == 'both' else math.ceil(FACTOR*p2/n2*len(u))
            populations.append(dict(type=label, population=pop, clones=len(u), cells=int(u['size'].sum()), positive=int(t.sum()), positive_clones=int((t > 0).sum()),
                                    day2_clones=n2, day2_positive=p2, day2_share=p2/n2, R=R, families=int(t[R:].sum()), contributing=max(0, int((t > 0).sum())-R)))
    populations = pd.DataFrame(populations)
    pooled = pd.DataFrame(summary).set_index('type')
    total = populations.groupby('type').agg(positive=('positive', 'sum'), clones=('clones', 'sum')).loc[pooled.index]
    assert (total.positive == pooled.positive).all() and (total.clones == pooled.clones).all()
    return dict(curves=pd.DataFrame(curves), summary=pd.DataFrame(summary), populations=populations)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    a = p.parse_args()
    for name, d in main().items():
        path = HERE/'results'/(name+'.csv')
        if a.write:
            path.parent.mkdir(exist_ok=True)
            d.to_csv(path, index=False, float_format='%.10g')
        else:
            pd.testing.assert_frame_equal(pd.read_csv(path), d, check_dtype=False, rtol=1e-8)
        print('Wrote' if a.write else 'Checked', name, len(d))
