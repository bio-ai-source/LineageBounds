"""Check every closed form of the article against complete enumeration of small cases.

python -B theory/enumerate_cases.py [--write]
Each function lists all assignments (or all samples) of a small problem and compares the
exact optimum with lineagebounds.py or with the formula stated in the theorem.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial
from pathlib import Path
import argparse
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from lineagebounds import PartialRecord, gain_excess, joint_curve, least_concentrated, minimum_gains, related_pairs


def records():
    """Supplemental Note S1: minima for families, sizes and occupancy, and the joint curve."""
    kinds = [(1, 0, 1), (1, 1, 0), (2, 1, 0), (2, 1, 1), (2, 2, 0), (3, 1, 1), (3, 2, 1), (3, 3, 0)]
    count = Counter()
    for N in range(1, 5):
        for size in range(1, N+1):
            for fam in combinations_with_replacement(kinds, size):
                rows = list(fam)+[(0, 0, 0)]*(N-size)
                for R in range(N+1):
                    got = minimum_gains(N, R, fam)
                    left = [[rows[i] for i in range(N) if i not in c] for c in combinations(range(N), R)]
                    gains = [sum(p for _, p, _ in o) for o in left]
                    mixed = [sum(p > 0 and q > 0 for _, p, q in o) for o in left]
                    assert got['families'] == min(gains) and got['maximum'] == max(gains) and got['mixed'] == min(mixed)
                    assert got['contributing'] == min(sum(p > 0 for _, p, _ in o) for o in left)
                    best = {}
                    for g, m in zip(gains, mixed):
                        best[m] = min(g, best.get(m, 99))
                    assert best == joint_curve(N, R, fam)
                    count['records'] += 1
    for N in range(1, 5):
        for g in combinations_with_replacement(range(4), N):
            for R in range(N+1):
                by = defaultdict(lambda: 99)
                for t in product(*(range(v+1) for v in g)):
                    low = sum(sorted(t)[:N-R])
                    for key in [(sum(t), None), (sum(t), sum(v > 0 for v in t))]:
                        by[key] = min(by[key], low)
                for (P, A), low in by.items():
                    H = max(0, P-sum(sorted(g)[N-R:]))
                    assert low == (H if A is None else max(H, A-R))
                    count['size lists'] += 1
    return count


def graphs(N, M):
    """Binary compatibility graphs up to relabeling: each endpoint is a set of compatible founders."""
    seen = set()
    for rows in combinations_with_replacement(range(2**N), M):
        key = min(tuple(sorted(sum(1 << p[j] for j in range(N) if r >> j & 1) for r in rows)) for p in permutations(range(N)))
        if key not in seen:
            seen.add(key)
            yield key


def matching(rows, N, r):
    """Largest number of endpoints assigned to compatible founders with capacity r."""
    held = [[] for _ in range(N)]

    def place(i, used):
        for j in range(N):
            if rows[i] >> j & 1 and j not in used:
                used.add(j)
                if len(held[j]) < r:
                    held[j].append(i)
                    return True
                for k, other in enumerate(held[j]):
                    if place(other, used):
                        held[j][k] = i
                        return True
        return False
    return sum(place(i, set()) for i in range(len(rows)))


def excess(g, r):
    return sum(max(0, v-r) for v in g)


def theorem1():
    count = Counter()
    for N, M in [(1, 4), (2, 3), (2, 4), (2, 5), (2, 6), (3, 3), (3, 4), (3, 5), (3, 6), (4, 4), (4, 5)]:
        for rows in graphs(N, M):
            F = [matching(rows, N, r) for r in range(M+1)]
            f = M-F[M]
            spectra = defaultdict(set)
            for p in product(range(N), repeat=M):
                cost = sum(not rows[i] >> j & 1 for i, j in enumerate(p))
                spectra[cost].add(tuple(sorted(Counter(p).values(), reverse=True)))
            count['graphs'] += 1
            for K in range(f, M+1):
                reach = set().union(*(spectra[c] for c in range(K+1)))
                H = [max(0, M-N*r, M-K-F[r]) for r in range(M+1)]
                g = tuple(least_concentrated(H))
                assert g in reach and all(excess(g, r) == H[r] <= min(excess(v, r) for v in reach) for r in range(M+1))
                assert related_pairs(g) == sum(H[1:]) == min(related_pairs(v) for v in reach)
                count['allowances'] += 1
                if N < 4 and M < 5:
                    # One additional founder that is compatible with every endpoint.
                    wide = [matching([v | 1 << N for v in rows], N+1, r) for r in range(M+1)]
                    assert all(max(0, M-(N+1)*r, M-K-wide[r]) == max(0, H[r]-r) for r in range(M+1))
                    count['omitted founder'] += 1
    return count


def paths(g):
    """Law of the sorted sample counts along a uniformly random order of all endpoints."""
    out = Counter()

    def walk(counts, left, ways, path):
        if not sum(left):
            out[tuple(path)] += ways
            return
        for i, v in enumerate(left):
            if v:
                c, l = list(counts), list(left)
                c[i] += 1
                l[i] -= 1
                walk(c, l, ways*v, path+[tuple(sorted(c, reverse=True))])
    walk([0]*len(g), list(g), 1, [])
    return out


def clipped(path):
    top = len(path)
    return tuple(sum(min(v, h) for v in s) for s in path for h in range(1, top+1))


def theorem2():
    """A coupling exists if and only if a flow saturates the bipartite graph of ordered paths."""
    import numpy as np
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_flow
    count = Counter()
    for M in range(2, 8):
        parts = [p for n in range(1, 5) for p in combinations_with_replacement(range(1, M+1), n) if sum(p) == M]
        laws = {}
        for p in parts:
            law = Counter()
            for q, w in paths(p).items():
                law[clipped(q)] += w
            laws[p] = law
        for x, y in permutations(parts, 2):
            if not all(excess(x, r) >= excess(y, r) for r in range(M+1)):
                continue
            a, b = list(laws[x].items()), list(laws[y].items())
            A, B = np.array([k for k, _ in a]), np.array([k for k, _ in b])
            edge = np.argwhere((A[:, None, :] <= B[None, :, :]).all(2))
            total = factorial(M)
            src = np.r_[np.zeros(len(a), int), 1+edge[:, 0], 1+len(a)+np.arange(len(b))]
            dst = np.r_[1+np.arange(len(a)), 1+len(a)+edge[:, 1], np.full(len(b), 1+len(a)+len(b))]
            cap = np.r_[[w for _, w in a], np.full(len(edge), total), [w for _, w in b]].astype(np.int32)
            n = 2+len(a)+len(b)
            assert maximum_flow(csr_matrix((cap, (src, dst)), shape=(n, n)), 0, n-1).flow_value == total
            count['ordered pairs of family sizes'] += 1
    return count


def pattern(labels):
    first = {}
    return tuple(first.setdefault(v, len(first)) for v in labels)


def corrupted(labels, e, N):
    yield labels
    if e:
        for i in range(len(labels)):
            for v in range(N):
                yield labels[:i]+(v,)+labels[i+1:]


def budget(rows, N, M, h, K, e):
    f = sum(v == 0 for v in rows)
    best = None
    for A in range(2**N):
        b = h*bin(A).count('1')+K-f+2*e+1
        if sum(v != 0 and v & ~A == 0 for v in rows) >= b and (best is None or b < best):
            best = b
    return best


def theorem3():
    count = Counter()
    for N, M in [(1, 3), (2, 3), (2, 4), (2, 5), (3, 3), (3, 4), (3, 5)]:
        maps = list(product(range(N), repeat=M))
        for rows in graphs(N, M):
            f = sum(v == 0 for v in rows)
            nested = all(a & b in (a, b) for a in rows for b in rows)
            for h, K, e in product(range(1, M), range(f, M), (0, 1)):
                if N*h < M or (e and M*N > 10):
                    continue
                null = {q for p in maps if sum(not rows[i] >> j & 1 for i, j in enumerate(p)) <= K for q in corrupted(p, e, N)}
                alt = {q for p in maps if max(Counter(p).values()) <= h for q in corrupted(p, e, N)}
                k0 = budget(rows, N, M, h, K, e)
                found = None
                for k in range(M+1):
                    if any(not {pattern([q[i] for i in S]) for q in null} & {pattern([q[i] for i in S]) for q in alt} for S in combinations(range(M), k)):
                        found = k
                        break
                assert found == k0, (N, M, rows, h, K, e, found, k0)
                count['fixed designs'] += 1
                if nested and k0 is not None:
                    # Smallest worst-case number of labels over all adaptive designs.
                    def depth(seen, a, b):
                        if not a or not b:
                            return 0
                        best = 99
                        for i in range(M):
                            if i in seen:
                                continue
                            s = seen+(i,)
                            keys = {pattern([q[j] for j in s]) for q in a | b}
                            worst = max(depth(s, {q for q in a if pattern([q[j] for j in s]) == key}, {q for q in b if pattern([q[j] for j in s]) == key}) for key in keys)
                            best = min(best, 1+worst)
                        return best
                    assert depth((), null, alt) == k0
                    count['adaptive designs'] += 1
    return count


def compositions(B, n):
    return [t for t in product(range(B+1), repeat=n) if sum(t) == B]


def partial():
    """Supplemental Note S9: classes, pair minimum, sampling law and error-free budgets."""
    count = Counter()
    for N, w in [(3, ()), (4, ()), (3, (1,)), (3, (2,)), (4, (2,)), (4, (1, 1)), (4, (1, 2)), (4, (2, 3)), (5, (1, 2))]:
        a = len(w)
        n = N-a
        for R, B in product(range(1, N), range(2, 7)):
            lists = compositions(B, n)
            for K, J in product(range(B+1), range(a+1)):
                r = PartialRecord(N, R, w, B, K, J)

                def fits(t):
                    fam = [(v, 1) for v in w]+[(v, 0) for v in t]
                    return any(sum(v for i, (v, _) in enumerate(fam) if i not in c) <= K and sum(m for i, (_, m) in enumerate(fam) if i not in c) <= J
                               for c in combinations(range(N), R))
                null = [t for t in lists if fits(t)]
                assert bool(null) == bool(r.classes)
                if not null:
                    continue
                count['limits'] += 1
                assert r.minimum_pairs() == min(related_pairs(t) for t in null)
                if r.open:
                    assert len(null) == len(lists)
                    continue
                assert all((r.required(t) <= K) == (t in null) for t in lists)
                for k in range(1, B+1):
                    samples = {t: Counter(r.required(Counter(s).values()) for s in combinations([i for i, v in enumerate(t) for _ in range(v)], k)) for t in lists}
                    laws = [r.tails(g, k) for g in r.spectra().values()]
                    for z in range(len(laws[0])):
                        assert max(v[z] for v in laws) == max(sum(c for q, c in samples[t].items() if q >= z) for t in null)
                        count['tail probabilities'] += 1
                    for t in lists:
                        for q in {tuple(sorted(Counter(s).values())) for s in combinations([i for i, v in enumerate(t) for _ in range(v)], k)}:
                            assert r.required(q) == max(sum(min(v, h) for v in q)-max(c*h-b for _, c, b in r.classes) for h in range(k+1))
                for t in lists:
                    k0 = r.budget(composition=t)
                    need = next((k for k in range(B+1) if min(samples_required(r, t, k)) > K), None)
                    assert k0 == need, (N, w, R, B, K, J, t, k0, need)
                    count['reference budgets'] += 1
    return count


def samples_required(r, t, k):
    cells = [i for i, v in enumerate(t) for _ in range(v)]
    return [r.required(Counter(s).values()) for s in combinations(cells, k)]


def main():
    rows = []
    for name, run in [('S1', records), ('S6', theorem1), ('S7', theorem2), ('S8', theorem3), ('S9', partial)]:
        for case, n in run().items():
            rows.append(f'{name},{case},{n}')
            print(rows[-1], flush=True)
    return 'note,cases,number\n'+'\n'.join(rows)+'\n'


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    a = p.parse_args()
    text = main()
    path = HERE/'cases.csv'
    if a.write:
        path.write_text(text)
    else:
        assert path.read_text() == text
        print('Matches', path.name)
