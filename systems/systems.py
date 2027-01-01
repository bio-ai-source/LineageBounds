"""Certified state changes in two mammalian systems with hidden founder links.

ES cells: NANOG loss, a definitely low endpoint descending from a definitely high founder.
HCT116:   an endpoint with more than twice the p53 signal of its founder.
python systems.py [--write]
"""
from pathlib import Path
import sys
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent


def binary(free, target, bag, n):
    """Size, occupancy and family minima; free founders can cover target cells without a change."""
    g = np.sort(np.bincount(bag))[::-1]
    t = np.sort(np.bincount(bag, weights=target).astype(int))[::-1]
    P, occupied = int(t.sum()), int((t > 0).sum())
    H = max(0, P-int(g[:free].sum()))
    return H, max(H, occupied-free), int(t[free:].sum()), max(0, occupied-free)


def scalar(x, y, bag, factor=2.0):
    """The same minima for y > factor*x, a nested family of compatible founders."""
    x = np.sort(np.asarray(x, float))[::-1]
    g = np.sort(np.bincount(bag))[::-1]
    g = np.r_[g, np.zeros(len(x)-len(g), int)]
    need = np.array([(y > factor*x[r]).sum() if r < len(x) else 0 for r in range(len(x))])
    H = max(0, int((need-np.r_[0, np.cumsum(g)[:-1]]).max()))
    cost = np.array([[(y[bag == b] > factor*v).sum() for v in x] for b in np.unique(bag)])
    i, j = linear_sum_assignment(cost)
    occupied = np.minimum(cost, 1)
    k, l = linear_sum_assignment(occupied)
    return H, max(H, int(occupied[k, l].sum())), int(cost[i, j].sum()), int(occupied[k, l].sum())


def run():
    d = pd.read_csv(HERE/'cells.csv.gz')
    rows = []
    for (study, field, arm), v in d.groupby(['study', 'field', 'arm'], sort=False):
        x, y = v[v.side == 'x'].set_index('founder').value, v[v.side == 'y']
        bag = pd.factorize(y.founder)[0]
        if study == 'ES cells':
            linked = (y.founder.map(x).to_numpy() == 1) & (y.value.to_numpy() == 0)
            H, O, G, F = binary(int((x != 1).sum()), (y.value == 0).to_numpy(), bag, len(x))
        else:
            linked = y.value.to_numpy() > 2*y.founder.map(x).to_numpy()
            H, O, G, F = scalar(x, y.value.to_numpy(), bag)
        assert H <= O <= G <= linked.sum()
        rows.append(dict(study=study, field=field, arm=arm, founders=len(x), endpoints=len(y), sizes=H, occupied=O, families=G,
                         recorded=int(linked.sum()), family_minimum=F, recorded_families=int(y.founder[linked].nunique())))
    a = pd.DataFrame(rows)
    s = a.groupby(['study', 'arm'], sort=False).sum(numeric_only=True).reset_index()
    return a, s


if __name__ == '__main__':
    a, s = run()
    print(a.to_string(index=False))
    print(s.to_string(index=False))
    for name, t in [('fields', a), ('summary', s)]:
        p = HERE/'results'/(name+'.csv')
        if '--write' in sys.argv:
            p.parent.mkdir(exist_ok=True)
            t.to_csv(p, index=False)
        else:
            pd.testing.assert_frame_equal(pd.read_csv(p), t, check_dtype=False)
            print('Matches', p.name)
