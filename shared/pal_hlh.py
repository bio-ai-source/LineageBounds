"""Reproduce the pal-1 and hlh-1 RNA example in Supplemental Note S3.

Run from Analysis with python -B shared/pal_hlh.py. Use the full RNA roster
and six expression rules, without branch restrictions. The assignment and
the independent check receive only anonymous, independently ordered lists.
"""
from collections import Counter
from pathlib import Path
import sys
import numpy as np
from analysis import Atlas, PRIMARY, RULES, assignment, cost_matrix, gather, marginal, save

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lineagebounds import shared_gains

GENES = ('pal-1', 'hlh-1')


def check_by_profile(profiles, families):
    """For each inventory of used profiles, keep its lowest cumulative cost."""
    frequencies = Counter(profiles)
    kinds = sorted(frequencies)
    caps = tuple(frequencies[k] for k in kinds)
    dp = {(0,) * len(kinds): 0}
    for p, h in families:
        if not (p or h):
            continue  # Zero-cost families can take the remaining founders.
        nxt = {}
        for used, cost in dp.items():
            for k, (a, b) in enumerate(kinds):
                if used[k] == caps[k]:
                    continue
                state = used[:k] + (used[k] + 1,) + used[k+1:]
                value = cost + (1-a)*p + (1-b)*h
                if state not in nxt or value < nxt[state]:
                    nxt[state] = value
        dp = nxt
    return min(dp.values())


def check_primary(x, t, joint):
    """Check the congestion of double-positive founders and the 65-call upper bound."""
    p, h = t
    assert not (x[1] & ~x[0]).any()
    top_h = np.argsort(-h)[:x[1].sum()]
    assert not p[h >= h[top_h].min()].any()  # Includes all ties at the cutoff.
    other = np.delete(p, top_h)
    remaining = int(x[0].sum() - len(top_h))
    attained = int(h[top_h].sum() + np.sort(other)[::-1][:remaining].sum())
    # Each matched pair can explain at most the sum of its two weights.
    founder_weight = 2*x[0] + x[1]
    family_weight = np.maximum.reduce([np.zeros_like(p), p-2, p+h-3])
    assert np.all(x.astype(int).T @ t <= founder_weight[:, None] + family_weight)
    assert attained == founder_weight.sum() + family_weight.sum() == t.sum() - joint


def main():
    a = Atlas()
    ix = []
    for gene in GENES:
        i, = np.flatnonzero(a.gene == gene)
        ix.append(i)
    summaries, families = [], []
    for rule in RULES:
        X, Y = a.calls(rule)
        X, T = X[ix], gather(Y[ix], a.link[a.read], len(a.x))
        # Independently sort the two rosters and preserve all within-profile calls.
        profiles = sorted(map(tuple, X.T.astype(int).tolist()))
        counts = sorted(map(tuple, T.T.tolist()), reverse=True)
        x = np.array(profiles, dtype=bool).T
        t = np.array(counts, dtype=int).T
        low = [marginal(x[i:i+1], t[i:i+1]) for i in range(2)]
        joint = shared_gains(x, t)
        assert joint == assignment(cost_matrix(x, t))  # Also checks a dual certificate.
        assert joint == check_by_profile(profiles, counts)
        if rule == PRIMARY:
            check_primary(x, t, joint)
        # Restore the reference order for scoring and the family-level data file.
        linked = ((~X)*T).sum(1)
        assert sum(low) <= joint <= linked.sum()
        summaries.append(dict(
            rule=rule, pal1_positive_founders=X[0].sum(), hlh1_positive_founders=X[1].sum(),
            double_positive_founders=X.all(axis=0).sum(), pal1_positive_endpoints=T[0].sum(),
            hlh1_positive_endpoints=T[1].sum(), pal1_minimum=low[0], hlh1_minimum=low[1],
            separate_sum=sum(low), joint_minimum=joint, increase=joint-sum(low),
            linked_total=linked.sum(), pal1_linked=linked[0], hlh1_linked=linked[1]))
        for j, name in enumerate(a.x.cell):
            families.append(dict(
                rule=rule, founder_position=name, pal1_founder=int(X[0, j]),
                hlh1_founder=int(X[1, j]), pal1_positive_endpoints=T[0, j],
                hlh1_positive_endpoints=T[1, j]))
    save(families, 'pal_hlh_families')
    print(save(summaries, 'pal_hlh').to_string(index=False))


if __name__ == '__main__':
    main()
