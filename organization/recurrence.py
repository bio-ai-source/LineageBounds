"""Test correspondence across ALR-1 recordings conditional on both family sizes and branch.

Fix the RW10757 families. Randomly permute the SYS139 families within strata
of identical branch and family sizes in the two recordings. The overlap in
each stratum is hypergeometric. Fractions keep its convolution exact.
"""
from csv import DictReader, DictWriter
from collections import defaultdict
from fractions import Fraction
from math import comb
from pathlib import Path

BASE = Path(__file__).resolve().parent
source = BASE / 'alr1_families.csv'
fields = ('RW10757','SYS139')
blocks = defaultdict(list)
with source.open() as f:
    for row in DictReader(f):
        sizes = tuple(int(float(row['size_'+s] or 0)) for s in fields)
        if min(sizes) < 1 or any(float(row['call_'+s]) != 0 for s in fields):
            continue
        blocks[(row['branch'], *sizes)].append(tuple(int(float(row['positive_'+s])) for s in fields))

def overlap(majority):
    obs = expected = count = left = right = 0
    dist = {0: Fraction(1)}
    for key, data in sorted(blocks.items()):
        n = len(data)
        pairs = [(2*x > majority * key[1], 2*y > majority * key[2]) for x, y in data]
        a = sum(x for x, _ in pairs)
        b = sum(y for _, y in pairs)
        count += n
        left += a
        right += b
        obs += sum(x and y for x, y in pairs)
        expected += Fraction(a*b,n)
        mix = defaultdict(Fraction)
        for k in range(max(0, a+b-n), min(a,b)+1):
            pk = Fraction(comb(a,k)*comb(n-a,b-k),comb(n,b))
            for h, pr in dist.items():
                mix[h+k] += pr*pk
        dist = mix
    assert sum(dist.values()) == 1 and sum(x*y for x,y in dist.items()) == expected
    prob = sum(q for k, q in dist.items() if k >= obs)
    return dict(rule='majority' if majority else 'any', families=count, strata=len(blocks),
                RW10757=left, SYS139=right, shared=obs, null_mean=float(expected), p_upper=float(prob),
                numerator=prob.numerator, denominator=prob.denominator)
rows = [overlap(0), overlap(1)]
assert [(r['families'], r['RW10757'], r['SYS139'], r['shared']) for r in rows] == [(92,11,22,11),(92,7,6,6)]
with (BASE/'recurrence.csv').open('w',newline='') as f:
    w=DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
