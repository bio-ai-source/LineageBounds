"""Sharp total transcript gains when genes share a single founder assignment.

Run from Analysis after atlas/rna.py: python -B shared/analysis.py
Only RNA annotations and terminal family counts enter the assignment objective.
The identity matching is used for the linked comparison after optimization.
All reported optima in summary.csv, unique.csv and literal.csv have integer dual
certificates checked by this script, including the branch-restricted optima.
"""
from pathlib import Path
import sys
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "transcriptome"))
from transcriptome import Atlas, RULES, gather

SEED = 618129
N_DRAWS = 200
N_ORDERS = 10
PRIMARY = "detected 10%"


def save(rows, name):
    table = pd.DataFrame(rows)
    table.to_csv(HERE / (name + ".csv"), index=False, float_format="%.12g")
    return table


def marginal(X, counts):
    """Sum of single-gene minima, with a separate ordering for each gene."""
    explanatory = np.sort(counts, axis=1)[:, ::-1]
    outside = np.arange(X.shape[1])[None, :] >= X.sum(axis=1)[:, None]
    return int(explanatory[outside].sum())


def cost_matrix(X, counts):
    """Rows are founder positions and columns are anonymous endpoint families."""
    # Accumulation is exact in binary64: factors are nonnegative integers,
    # each founder factor is binary, and even the largest possible column sum
    # is below the exact-integer cutoff. Use BLAS for the repeated controls.
    assert counts.min() >= 0 and counts.sum(axis=0, dtype=np.int64).max() < 2**53
    return ((~X).astype(np.float64).T @ counts.astype(np.float64)).astype(np.int64)


def assignment(cost, branch=None, certify=True):
    """Optimize integer costs and, optionally, verify a matching dual bound."""
    n = len(cost)
    allowed = (np.ones((n, n), bool) if branch is None else
               (branch[:, None] == branch[None, :]))
    rows, perm = linear_sum_assignment(np.where(allowed, cost, np.inf))
    assert np.array_equal(rows, np.arange(n)) and allowed[rows, perm].all()
    chosen = cost[rows, perm]
    value = int(chosen.sum())
    if certify:
        # On the optimal matching set u_i = C_i,perm(i) - v_perm(i).
        # The remaining inequalities are differences of column potentials.
        # Shortest paths from a zero-cost source give feasible integer v.
        delta = np.where(allowed, cost - chosen[:, None], np.int64(10**14))
        v = np.zeros(n, dtype=np.int64)
        for _ in range(n):
            new = (v[perm, None] + delta).min(axis=0)
            if np.array_equal(new, v):
                break
            v = new
        u = chosen - v[perm]
        assert np.all((u[:, None] + v[None, :])[allowed] <= cost[allowed])
        assert int(u.sum() + v.sum()) == value
    return value


def tests():
    """Exhaustively compare small masked records and check family relabeling."""
    rng = np.random.default_rng(SEED)
    for n in range(2, 7):
        for _ in range(20):
            X = rng.random((7, n)) <= .4
            t = rng.integers(0, 5, (7, n))
            branch = rng.integers(0, 3, n)
            C = cost_matrix(X, t)
            p = np.asarray(list(permutations(range(n))))
            valid = (branch[p] == branch[None, :]).all(1)
            total = C[np.arange(n)[None, :], p].sum(1)
            assert assignment(C) == total.min()
            assert assignment(C, branch) == total[valid].min()
            assert assignment(C) == assignment(C[:, rng.permutation(n)])
            assert marginal(X, t) <= total.min()
            assert sum(assignment(cost_matrix(x[None], z[None])) for x, z in zip(X, t)) == marginal(X, t)


def summary(X, t, branch):
    """Both objectives use all supplied genes, including zero-count rows."""
    C = cost_matrix(X, t)
    free = assignment(C)
    local = assignment(C, branch)
    single = marginal(X, t)
    per_branch = 0
    for b in np.unique(branch):
        keep = branch == b
        per_branch += marginal(X[:, keep], t[:, keep])
    linked = int(np.trace(C))
    assert single <= free <= local <= linked
    assert single <= per_branch <= local
    out = dict(marginal=single, shared=free, marginal_branch=per_branch,
               shared_branch=local, linked=linked)
    if linked:
        out |= {k + "_share": v / linked for k, v in out.items() if k != "linked"}
    return out


def panels(X, t, primary):
    """Nested gene panels. All panels use anonymous families without branches.

    Each order is independently shuffled. Adjacent panels are joined to double
    the maximum panel size. A final short panel is retained at every step.
    """
    rows, rng = [], np.random.default_rng(SEED + 1)
    n = len(X)
    for repeat in range(1, N_ORDERS + 1):
        order = rng.permutation(n)
        previous = primary["marginal"]
        rows.append(dict(order=repeat, panel_size=1, panels=n, total=previous,
                         linked=primary["linked"], share=previous/primary["linked"]))
        # Store costs for pairs, not a complete gene-by-founder-by-family tensor.
        # A final short panel, including a single gene, is always kept.
        x, z = (~X[order]).astype(np.int32), t[order].astype(np.int32)
        if n % 2:
            x = np.vstack([x, np.zeros_like(x[:1])])
            z = np.vstack([z, np.zeros_like(z[:1])])
        costs = x[::2, :, None] * z[::2, None, :]
        costs += x[1::2, :, None] * z[1::2, None, :]
        size = 2
        while True:
            total = sum(int(c[linear_sum_assignment(c)].sum()) for c in costs)
            assert previous <= total <= primary["shared"]
            rows.append(dict(order=repeat, panel_size=min(n, size), panels=len(costs),
                             total=total, linked=primary["linked"], share=total/primary["linked"]))
            if len(costs) == 1:
                assert total == primary["shared"]
                break
            count = len(costs)//2
            costs[:2*count:2] += costs[1:2*count:2]
            costs = costs[::2]
            previous, size = total, size*2
        del costs
    return save(rows, "panels")


def select_one_per_group(labels):
    """Select one position per label in a vector supplied in random order."""
    return np.unique(labels, return_index=True)[1]


def reduced(a, X, Y, branch):
    """Restrict the reference once per draw. Keep the primary gene set fixed."""
    rng, rows = np.random.default_rng(SEED + 2), []
    xlab = a.x.annotation.to_numpy(str)
    ylab = a.y.annotation.iloc[a.read].to_numpy(str)
    xname = a.x.cell.to_numpy(str)
    yname = a.y.cell.iloc[a.read].to_numpy(str)
    link = a.link[a.read]

    def prune(x, y):
        remap = np.full(len(xlab), -1)
        remap[x] = np.arange(len(x))
        ix = remap[link[y]]
        assert np.all(ix >= 0)
        assert len(x) == len(np.unique(xlab[x])) and len(y) == len(np.unique(ylab[y]))
        t = gather(Y[:, y], ix, len(x))
        return dict(genes=len(X), founders=len(x), endpoints=len(y),
                    nonempty=int(np.unique(ix).size), **summary(X[:, x], t, branch[x]))

    for draw in range(1, N_DRAWS + 1):
        p = rng.permutation(len(xlab))
        x = np.sort(p[select_one_per_group(xlab[p])])
        p = rng.permutation(np.flatnonzero(np.isin(link, x)))
        y = np.sort(p[select_one_per_group(ylab[p])])
        rows.append(dict(draw=draw, **prune(x, y)))
    unique = save(rows, "unique")
    x = np.flatnonzero(xlab == xname)
    y = np.flatnonzero((ylab == yname) & np.isin(link, x))
    literal = save([prune(x, y)], "literal")
    return unique, literal


def main():
    tests()
    a = Atlas()
    branch = a.x.branch.to_numpy(str)
    link = a.link[a.read]
    rows = []
    for rule in RULES:
        X, Y = a.calls(rule)
        keep = X.any(axis=1) & Y.any(axis=1)
        x, y = X[keep], Y[keep]
        t = gather(y, link, len(a.x))
        row = dict(rule=rule, genes=len(x), founders=len(a.x), endpoints=len(link),
                   **summary(x, t, branch))
        rows.append(row)
        if rule == PRIMARY:
            base = x, y, t, row
    q = save(rows, "summary")
    print(q.to_string(index=False), flush=True)
    x, y, t, row = base
    p = panels(x, t, row)
    print(p.groupby("panel_size").share.agg(["min", "mean", "max"]), flush=True)
    u, l = reduced(a, x, y, branch)
    print(u.quantile([.025, .5, .975]).T, flush=True)
    print(l.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
