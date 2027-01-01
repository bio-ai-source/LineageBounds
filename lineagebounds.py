"""LineageBounds: exact statements about state changes in incomplete lineage records.

A record describes N founders at a first time point, R of which are positive or
unresolved, and the anonymous families of their retained descendants at a second
time point. A gain is a positive descendant of a negative founder. To analyze losses,
exchange the two states. Every quantity below is exact and holds for all assignments
of families to founders that the record allows. The single-reporter calculations use the standard library.
shared_gains also uses NumPy and SciPy.

Three tasks
    certify  minimum_gains, branch_minimum, joint_curve, marker_gains, shared_gains
    test     concentration (gains concentrated within families, founder states hidden)
    design   PartialRecord (required pairs, exact test, power and label budgets)

Command line
    python lineagebounds.py record.json
    python lineagebounds.py record.json --gains 45 --mixed 15 --labels 45

record.json holds N, R and families, a list of [size, positive, negative] counts per
family. Unresolved endpoints belong to the size only. Founders without retained
descendants count in N. Optional entries are branch, one label per family, and
founders, the numbers [N, R] for each branch label.
"""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from itertools import accumulate
from math import comb, exp, log
from pathlib import Path
import json

__version__ = '1.0.0'


def _check(N, R, families):
    rows = [tuple(int(v) for v in f) for f in families]
    if not rows or not 0 <= R <= N or len(rows) > N:
        raise ValueError('Expected 0 <= R <= N and between 1 and N families')
    if any(len(f) != 3 or min(f) < 0 or f[1]+f[2] > f[0] for f in rows):
        raise ValueError('Each family needs size >= positive + negative, all nonnegative')
    return rows


def _prefix(values):
    return [0]+list(accumulate(sorted(values, reverse=True)))


def minimum_gains(N, R, families):
    """Minimum gains for family sizes, for sizes and occupancy, and for families with cell states.

    contributing: minimum number of families with a gain; layers: the same for at least
    1, 2, ... gains; mixed: minimum number of mixed families from negative founders;
    maximum: the largest number of gains that the record allows."""
    rows = _check(N, R, families)
    t = [p for _, p, _ in rows]
    P, k = sum(t), min(R, len(rows))
    size = max(0, P-_prefix(s for s, _, _ in rows)[k])
    layers = [max(0, sum(v >= h for v in t)-R) for h in range(1, max(t)+1)]
    mixed = sum(p > 0 and q > 0 for _, p, q in rows)
    low = sorted(t+[0]*(N-len(t)))
    return dict(positive=P, sizes=size, occupied=max(size, layers[0] if layers else 0), families=P-_prefix(t)[k],
                contributing=layers[0] if layers else 0, layers=[v for v in layers if v], mixed=max(0, mixed-R),
                maximum=P-sum(low[:R]))


def branch_minimum(branches):
    """Sum of family minima when branch labels are known. branches: list of (N, R, families)."""
    return sum(minimum_gains(*b)['families'] if b[2] else 0 for b in branches)


def joint_curve(N, R, families):
    """Fewest gains at each attainable number of mixed families from negative founders."""
    rows = _check(N, R, families)
    U = _prefix(p for _, p, q in rows if p and q)
    V = _prefix([p for _, p, q in rows if not (p and q)]+[0]*(N-len(rows)))
    a, P = len(U)-1, sum(p for _, p, _ in rows)
    return {a-b: P-U[b]-V[R-b] for b in range(min(a, R), max(0, R-N+a)-1, -1)}


def concentration(N, R, families, branch=None, weight=2):
    """Evidence that gains concentrate within families when founder states are hidden.

    Families are grouped into blocks by branch, size and number of resolved endpoints. Under
    the null model the positives of a block are placed uniformly among the resolved endpoints
    of its families from negative founders. Returns the smallest e-value and the smallest
    shortfall of mixed families over all placements of the N-R negative founders."""
    rows = _check(N, R, families)
    if weight <= 1:
        raise ValueError('The weight must exceed 1')
    blocks = defaultdict(list)
    for (s, p, q), b in zip(rows, branch or [None]*len(rows)):
        blocks[b, s, p+q].append(p)
    blocks[None, 0, 0] += [0]*(N-len(rows))
    evidence, shortfall = [0.], [0.]
    for (_, _, d), t in blocks.items():
        e, s = _block(t, d, weight)
        evidence, shortfall = _merge(evidence, e), _merge(shortfall, s)
    return exp(evidence[N-R]), shortfall[N-R]


def _block(t, d, w):
    """Smallest log e-value and shortfall for each number of negative founders in one block."""
    if d == 0:
        return [0.]*(len(t)+1), [0.]*(len(t)+1)
    most = [{0: 0}]+[{} for _ in t]  # most[a][p]: most mixed families among a families with p positives
    for i, v in enumerate(t):
        for a in range(i, -1, -1):
            for p, m in most[a].items():
                k = m+(0 < v < d)
                most[a+1][p+v] = max(k, most[a+1].get(p+v, 0))
    unit = [comb(d, i)+(w-1)*((i == 0)+(i == d)) for i in range(d+1)]
    e, s, series = [0.], [0.], [1]
    for a in range(1, len(t)+1):
        series = [sum(series[j]*unit[i-j] for j in range(max(0, i-d), min(i, len(series)-1)+1)) for i in range(len(series)+d)]
        n = a*d
        e.append(min((a-m)*log(w)+log(comb(n, p))-log(series[p]) for p, m in most[a].items()))
        s.append(min(a*(1-(comb(p, d)+comb(n-p, d))/comb(n, d))-m for p, m in most[a].items()))
    return e, s


def _merge(u, v):
    out = [float('inf')]*(len(u)+len(v)-1)
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            out[i+j] = min(out[i+j], x+y)
    return out


def least_concentrated(excess):
    """Family sizes from the minimum excesses H_0, H_1, ..., ending in 0 (Theorem 1)."""
    H = list(excess)+[0, 0]
    return sorted((r for r in range(1, len(H)-1) for _ in range(H[r-1]-2*H[r]+H[r+1])), reverse=True)


def gain_excess(B, n, r, K):
    """Minimum excess of B positive cells above each capacity when n founders, r of them
    positive, are available and at most K gains are allowed."""
    return [max(0, B-n*h, B-K-r*h) for h in range(B+1)]


def related_pairs(sizes):
    return sum(comb(int(v), 2) for v in sizes)


class PartialRecord:
    """Mixed families that are grouped, and B further positive cells whose families are unknown.

    grouped: positive counts of the grouped mixed families (empty if none is grouped).
    ungrouped: number of ungrouped positive cells.
    gains, mixed: proposed limits on gains and on mixed families from negative founders."""

    def __init__(self, N, R, grouped, ungrouped, gains, mixed=None):
        w = sorted(int(v) for v in grouped)
        a, B = len(w), int(ungrouped)
        J = a if mixed is None else mixed
        if not (0 <= R <= N and a < N and B > 0 and gains >= 0 and (not w or w[0] > 0)):
            raise ValueError('Invalid partial record')
        cost = [0]+list(accumulate(w))
        self.n, self.B, self.K = N-a, B, gains
        rows = [(j, R-a+j, cost[j]) for j in range(max(0, a-R), min(a, J, N-R)+1)]
        # (mixed families from negative founders, positive founders left, gains already required)
        self.classes = [c for c in rows if c[2] <= gains and (c[1] > 0 or c[2]+B <= gains)]
        self.open = any(c[1] == 0 for c in self.classes)

    def spectra(self):
        """Least-concentrated sizes of the ungrouped cells in every class of histories."""
        return {j: least_concentrated(gain_excess(self.B, self.n, r, min(self.B, self.K-b))) for j, r, b in self.classes}

    def minimum_pairs(self):
        """Fewest related pairs among the ungrouped cells. None if the limits are already excluded."""
        return min((related_pairs(g) for g in self.spectra().values()), default=None)

    def required(self, sizes):
        """Gains required by the grouped families and by a (complete or sampled) list of family sizes."""
        c = _prefix(sizes)
        return min(b+c[-1]-c[min(r, len(c)-1)] for _, r, b in self.classes)

    def budget(self, composition=None, cap=None, errors=0):
        """Labels that separate the limits without error from a reference composition of the
        ungrouped cells, or from every composition with at most cap cells per family.
        0: already excluded. None: no number of labels suffices."""
        if not self.classes:
            return 0
        if self.open:
            return None
        c = _prefix(composition) if composition is not None else None
        top = lambda r: c[min(r, len(c)-1)] if c else min(self.B, cap*r)
        k = 1+2*errors+max(self.K-b+top(r) for _, r, b in self.classes)
        return k if k <= self.B else None

    def tails(self, composition, k):
        """Number of k-subsets of the ungrouped cells whose required gains are at least 0, 1, ..."""
        m = max(r for _, r, _ in self.classes)
        tab = [defaultdict(int) for _ in range(k+1)]
        tab[0][(0,)*m] = 1
        used = 0

        @lru_cache(None)
        def insert(top, i):
            return top if not m or i <= top[-1] else tuple(sorted(top[:-1]+(i,), reverse=True))
        for v in sorted(x for x in composition if x):
            for s in range(min(k-1, used), -1, -1):
                for top, ways in tab[s].items():
                    for i in range(1, min(v, k-s)+1):
                        tab[s+i][insert(top, i)] += ways*comb(v, i)
            used += v
        count = [0]*(max(b for _, _, b in self.classes)+k+2)
        for top, ways in tab[k].items():
            count[min(b+k-sum(top[:r]) for _, r, b in self.classes)] += ways
        for z in range(len(count)-2, -1, -1):
            count[z] += count[z+1]
        assert count[0] == comb(self.B, k)
        return count

    def test(self, k, alpha=.05):
        """Critical value and exact size of the test based on k labeled cells."""
        if self.open or not self.classes:
            raise ValueError('The limits are untestable or already excluded')
        laws = [self.tails(g, k) for g in self.spectra().values()]
        worst = [max(v) for v in zip(*laws)]
        cut = next(z for z, v in enumerate(worst) if v <= alpha*comb(self.B, k))
        return cut, worst[cut]/comb(self.B, k)

    def power(self, composition, k, alpha=.05):
        """Probability that k labeled cells reject the limits for a given composition."""
        return self.tails(composition, k)[self.test(k, alpha)[0]]/comb(self.B, k)


def report(d, gains=None, mixed=None, labels=None, alpha=.05):
    """All results for one record as a dictionary."""
    N, R, families, branch = d['N'], d['R'], _check(d['N'], d['R'], d['families']), d.get('branch')
    e, s = concentration(N, R, families, branch)
    out = dict(founders=N, positive_founders=R, endpoints=sum(f[0] for f in families), minimum=minimum_gains(N, R, families),
               fewest_gains_by_mixed_families=joint_curve(N, R, families), concentration=dict(smallest_evidence=e, smallest_shortfall=s))
    if branch and 'founders' in d:
        out['minimum']['branches'] = branch_minimum([(n, r, [f for f, b in zip(families, branch) if b == k]) for k, (n, r) in d['founders'].items()])
    if gains is not None:
        # Mixed families are treated as grouped, all other positive cells as ungrouped.
        grouped = [p for _, p, q in families if p and q]
        rest = [p for _, p, q in families if p and not q]
        r = PartialRecord(N, R, grouped, sum(rest), gains, mixed)
        out['partial'] = dict(gains=gains, mixed=mixed, grouped_families=len(grouped), ungrouped_cells=r.B, classes=len(r.classes), excluded=not r.classes,
                              required_pairs=r.minimum_pairs(), recorded_pairs=related_pairs(rest), error_free_labels=r.budget(rest))
        if labels and r.classes and not r.open:
            cut, size = r.test(labels, alpha)
            out['partial']['test'] = dict(labels=labels, level=alpha, critical_value=cut, size=size, power=r.power(rest, labels, alpha))
    return out


def describe(o):
    m, c = o['minimum'], o['concentration']
    lines = [f"Founders {o['founders']}, positive or unresolved {o['positive_founders']}. Endpoints {o['endpoints']}, positive {m['positive']}.",
             f"Certified gains: {m['sizes']} from sizes, {m['occupied']} with occupied families, {m['families']} from families with cell states"
             + (f", {m['branches']} with branch labels." if 'branches' in m else '.'),
             f"At least {m['contributing']} families contain a gain. At least {m['mixed']} mixed families have negative founders.",
             f"Concentration within families: smallest e-value {c['smallest_evidence']:,.4g}, smallest shortfall {c['smallest_shortfall']:.1f} mixed families."]
    if 'partial' in o:
        q = o['partial']
        lines += ['', f"Limits: {q['gains']} gains"+('' if q['mixed'] is None else f", {q['mixed']} mixed families from negative founders"),
                  f"Record: {q['grouped_families']} grouped mixed families, {q['ungrouped_cells']} ungrouped positive cells."]
        if q['excluded']:
            lines.append('The grouped families alone exclude the limits.')
        else:
            lines.append(f"The limits require at least {q['required_pairs']} related pairs among the ungrouped cells. The record contains {q['recorded_pairs']}.")
            lines.append(f"Labels for a decision without error: {q['error_free_labels'] or 'no number suffices'}.")
        if 'test' in q:
            t = q['test']
            lines.append(f"With {t['labels']} labels, the exact test at level {t['level']} rejects the limits at {t['critical_value']} or more required gains "
                         f"(size {t['size']:.4f}, power {t['power']:.4f}).")
    return '\n'.join(lines)


def main():
    p = ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('--version', action='version', version=f'%(prog)s {__version__}')
    p.add_argument('record', type=Path, help='JSON file with N, R and families')
    p.add_argument('--gains', type=int, help='proposed limit on gains')
    p.add_argument('--mixed', type=int, help='proposed limit on mixed families from negative founders')
    p.add_argument('--labels', type=int, help='number of ungrouped positive cells to label')
    p.add_argument('--alpha', type=float, default=.05, help='level of the test (default 0.05)')
    p.add_argument('--json', action='store_true', help='print all results as JSON')
    a = p.parse_args()
    out = report(json.loads(a.record.read_text()), a.gains, a.mixed, a.labels, a.alpha)
    print(json.dumps(out, indent=2) if a.json else describe(out))


def marker_gains(positive_counts, D, R, paired=None):
    """Minimum gains from marker-positive, reporter-negative founders.

    Provide one positive count per family, including zero for empty families.
    D marks RNA-positive positions. R includes unresolved reporters. Optional
    paired counts known RNA-positive, protein-negative positions.
    """
    t = sorted(positive_counts)
    N = len(t)
    if any(int(x) != x or x < 0 for x in t + [D, R]) or max(D, R) > N:
        raise ValueError('Invalid counts or margins')
    k = max(0, D - R)
    if paired is not None:
        if int(paired) != paired or not k <= paired <= min(D, N - R):
            raise ValueError('Incompatible paired founders')
        k = paired
    return sum(t[:int(k)])


def shared_gains(founder_calls, family_counts, founder_branches=None, family_branches=None):
    """Minimum total RNA gains across genes, with optional independent branch lists.

    Rows are genes, columns are founder positions or anonymous families. Use
    resolved binary founder calls and counts of definitely positive endpoints.
    Pad empty families with zero columns. Requires NumPy and SciPy.
    """
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    X, t = np.asarray(founder_calls), np.asarray(family_counts)
    if X.ndim != 2 or t.shape != X.shape or X.size == 0:
        raise ValueError('Two nonempty genes-by-positions matrices of equal shape required')
    if not np.isin(X, [0, 1]).all() or not (np.isfinite(t) & (t >= 0) & (t == np.floor(t))).all():
        raise ValueError('Expected binary calls and nonnegative integer family counts')
    n = t.shape[1]
    if t.max() * float(t.size) >= 2**53:
        raise ValueError('Objective may exceed the exact integer range of the solver')
    cost = (1-X.astype(float)).T @ t.astype(float)
    if founder_branches is not None or family_branches is not None:
        a, b = np.asarray(founder_branches), np.asarray(family_branches)
        if a.shape != (n,) or b.shape != (n,):
            raise ValueError('Supply a branch per founder and a branch per family')
        cost[a[:, None] != b[None, :]] = np.inf
    return int(cost[linear_sum_assignment(cost)].sum())


if __name__ == '__main__':
    main()


