"""Operating characteristics of the hidden-founder concentration test.

For each of the 160 reporter profiles the recorded founder states, family sizes, resolved
counts and block margins are kept. Positive calls are redistributed within matched blocks,
either uniformly (null) or with a fraction of the gained cells placed as entirely positive
families (coherence). The founder states are then hidden and the minimum evidence over all
admissible histories is computed at weight two, as in organization/robust.py.
Run with --write to repeat the simulation (about four minutes on two cores). The default checks the floating-point
recursion against the exact values of the recorded data and the stored summary.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb, log
from multiprocessing import Pool
from pathlib import Path
import argparse, sys
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'organization'))
from organize import inputs

SEED = 71023
NULL, ALTERNATIVE = 200, 40
LEVELS = (.5, .6, .7, .8, .9, 1.)


@lru_cache(None)
def poly(a, d):
    """Coefficients of ((1+z)^d + 1 + z^d)^a."""
    if a == 0:
        return (1,)
    base = [comb(d, i) for i in range(d+1)]
    base[0] += 1
    base[d] += 1
    old = poly(a-1, d)
    out = [0]*(1+a*d)
    for j, k in enumerate(old):
        for i, b in enumerate(base):
            out[j+i] += k*b
    return tuple(out)


@lru_cache(None)
def table(a, d):
    """Log evidence of a block without mixed families, for every positive count."""
    if a == 0 or d == 0:
        return np.zeros(1+a*d)
    c = poly(a, d)
    return np.array([a*log(2)+log(comb(a*d, p))-log(c[p]) for p in range(a*d+1)])


def block(ts, d):
    """Smallest log evidence for each number of negative founders in one block."""
    n = len(ts)
    if d == 0:
        return np.zeros(n+1)
    top = sum(ts)
    best = np.full((n+1, top+1), -1, np.int16)
    best[0, 0] = 0
    for i, t in enumerate(ts):
        gain = int(0 < t < d)
        prev = best[:i+1, :top+1-t]
        move = np.where(prev >= 0, prev+gain, -1)
        best[1:i+2, t:] = np.maximum(best[1:i+2, t:], move)
    out = np.empty(n+1)
    for a in range(n+1):
        p = np.flatnonzero(best[a] >= 0)
        out[a] = (table(a, d)[p]-best[a, p]*log(2)).min()
    return out


def merge(u, v):
    n = len(u)+len(v)-1
    s = np.full(n, np.inf)
    for i, x in enumerate(u):
        s[i:i+len(v)] = np.minimum(s[i:i+len(v)], x+v)
    return s


def evidence(groups, counts, negatives):
    total = np.zeros(1)
    for key, ix in groups.items():
        total = merge(total, block(sorted(counts[ix].tolist()), key[2]))
    return total[negatives]


def prepare(d):
    x = d.call.to_numpy()
    y = d.positive.to_numpy()
    known = y+d.negative.to_numpy()
    hidden, matched = defaultdict(list), defaultdict(list)
    for i, (b, s, k, c) in enumerate(zip(d.branch, d['size'], known, x)):
        hidden[(b, s, k)].append(i)
        matched[(b, s, k, c)].append(i)
    return x, y, known, {k: np.array(v) for k, v in hidden.items()}, {k: np.array(v) for k, v in matched.items()}


def redistribute(y, matched, rng, coherence):
    out = y.copy()
    for (b, s, k, c), ix in matched.items():
        p = int(y[ix].sum())
        if len(ix) < 2 or not 0 < p < k*len(ix):
            continue
        full = 0
        if c == 0 and coherence:
            full = int(coherence*p)//k
        order = rng.permutation(ix)
        out[ix] = 0
        out[order[:full]] = k
        rest = order[full:]
        if len(rest) and p-full*k:
            out[rest] = rng.multivariate_hypergeometric([k]*len(rest), p-full*k, method='marginals')
    return out


def run(job):
    i, panel, f, d = job
    x, y, known, hidden, matched = prepare(d)
    n = int((x == 0).sum())
    rows = [dict(panel=panel, file=f, coherence=-1., draw=0, evidence=evidence(hidden, y, n))]
    for coherence, draws in [(0., NULL)]+[(c, ALTERNATIVE) for c in LEVELS]:
        rng = np.random.default_rng([SEED, i, int(100*coherence)])
        for j in range(draws):
            z = redistribute(y, matched, rng, coherence)
            assert z.sum() == y.sum() and (z <= known).all()
            rows.append(dict(panel=panel, file=f, coherence=coherence, draw=j, evidence=evidence(hidden, z, n)))
    return rows


def recorded():
    exact = pd.read_csv(HERE.parent/'organization/concentration.csv').query('information=="anonymous" and weight==2')
    exact = exact.set_index(['panel', 'file']).evidence
    for panel, f, d, _ in inputs():
        x, y, known, hidden, matched = prepare(d)
        assert abs(evidence(hidden, y, int((x == 0).sum()))-log(exact[panel, f])) < 1e-9, f
    print('Matched the exact evidence of', len(exact), 'recorded profiles')


def summarize(d):
    d = d[d.coherence >= 0]
    out = d.assign(single=d.evidence >= log(20), family=d.evidence >= log(3200)).groupby(['panel', 'coherence']).agg(
        profiles=('file', 'nunique'), datasets=('draw', 'size'), above_20=('single', 'sum'), above_3200=('family', 'sum'),
        largest=('evidence', 'max')).reset_index()
    out['largest'] = np.exp(out.largest)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    recorded()
    path = HERE/'results/concentration_null.csv'
    if args.write:
        jobs = [(i, panel, f, d) for i, (panel, f, d, _) in enumerate(inputs())]
        with Pool(2) as pool:
            rows = [r for v in pool.imap_unordered(run, jobs, chunksize=1) for r in v]
        out = summarize(pd.DataFrame(rows))
        out.to_csv(path, index=False, float_format='%.6g')
    out = pd.read_csv(path)
    print(out.to_string(index=False))
    null = out[out.coherence == 0]
    assert null.above_20.sum() <= .05*null.datasets.sum() and null.above_3200.sum()*3200 <= null.datasets.sum()
