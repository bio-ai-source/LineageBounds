"""Compare sharp gain bounds with point estimates computed from the same masked records.

Reporter panels: 160 profiles with positive founders. Transcriptome: genes positive in at least
one founder and one endpoint. Every method sees the founder states, the terminal families
and their states. LineageOT additionally sees the complete transcriptomes.
Run with --write to refresh results/. The default recomputes and compares.
"""
from itertools import combinations, product
from pathlib import Path
import argparse, sys
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'transcriptome'))
from transcriptome import Atlas, bounds, gather, reporters

# Switching models with independent founder states and with exactly R positive founders.
MODELS = {'Two-state model': dict(constrained=False), 'Constrained two-state model': dict(constrained=True)}


def frequency(R, P, N, M):
    """Excess of terminal positives over proportional growth of the positive founders.
    Equals the balanced optimal-transport solution for a two-state cost."""
    return np.maximum(0, P-R*M/N)


def parsimony(x, t, z):
    """Assign the positive founders so that the number of changed endpoints is smallest."""
    r = int(x.sum())
    order = np.lexsort((-t, -(t-z)))
    return t.sum()-t[order[:r]].sum()


def log_symmetric(v, k):
    """log e_k(exp(v)) for every row of v, where e_k is the elementary symmetric polynomial of degree k."""
    n = v.shape[1]
    flip = 2*k > n  # e_k(w) = prod(w) * e_{n-k}(1/w)
    out = np.where(flip, v.sum(1), 0.)
    v, k = np.where(flip[:, None], -v, v), np.where(flip, n-k, k)
    order = -np.sort(-v, 1)
    rows, j = np.arange(len(v)), np.clip(k, 1, n-1)
    shift = (order[rows, j-1]+order[rows, j])/2
    u = v-shift[:, None]
    p = 1/(1+np.exp(-u))
    done = 0
    for top in (2, 5, 10, 20, 35, n):
        i = np.flatnonzero((k > done) & (k <= top))
        done = top
        if len(i):
            # Distribution of a sum of independent indicators, up to the largest order needed.
            f = np.zeros((len(i), k[i].max()+1))
            f[:, 0] = 1
            for q in p[i].T[:, :, None]:
                f[:, 1:] = f[:, 1:]*(1-q)+f[:, :-1]*q
                f[:, :1] *= 1-q
            out[i] += np.log(f[np.arange(len(i)), k[i]])+k[i]*shift[i]+np.logaddexp(0, u[i]).sum(1)
    return out


def two_state(R, t, z, constrained, ordered=True, limit=12., starts=5):
    """Maximum-likelihood switching between two states with hidden founder states, one row per profile.

    Each descendant of a negative founder gains expression with one probability, and each
    descendant of a positive founder loses it with another. Founders are either positive
    independently with probability R/N, or exactly R of them are positive (constrained), as in
    the bounds. If ordered, descendants of positive founders are at least as likely to be
    positive, which fixes the meaning of the two hidden states. The likelihood is evaluated on a
    grid of both log odds, refined from its highest local maxima by a pattern search, and
    maximized. Returns the expected number of gains."""
    t, z = np.atleast_2d(t).astype(float), np.atleast_2d(z).astype(float)
    m, n = t.shape
    R = np.broadcast_to(R, m).astype(int)
    prior = np.log(R/n)-np.log1p(-np.minimum(R/n, 1-1e-15))
    lp = lambda x: -np.logaddexp(0, -x)[:, None]

    def odds(a, b, i):
        """Log odds that each family has a positive founder, and the log-likelihood if none has."""
        none = t[i]*lp(a)+z[i]*lp(-a)
        return t[i]*lp(-b)+z[i]*lp(b)-none, none.sum(1)

    def total(v, i):
        return log_symmetric(v, R[i]) if constrained else np.logaddexp(0, v+prior[i][:, None]).sum(1)

    def fit(a, b, i):
        v, none = odds(a, b, i)
        value = total(v, i)+none
        return np.where(a+b > 1e-12, -np.inf, value) if ordered else value

    def climb(best, a, b, step, stop):
        """Pattern search with halved steps, for the profiles with a positive step."""
        while (step > stop).any():
            i = np.flatnonzero(step > stop)
            top, ta, tb = best[i].copy(), a[i].copy(), b[i].copy()
            for dx, dy in product((-1, 0, 1), repeat=2):
                if dx or dy:
                    x, y = np.clip(a[i]+dx*step[i], -limit, limit), np.clip(b[i]+dy*step[i], -limit, limit)
                    v = fit(x, y, i)
                    up = v > top+1e-9
                    top[up], ta[up], tb[up] = v[up], x[up], y[up]
            moved = top > best[i]
            best[i], a[i], b[i] = top, ta, tb
            step[i[~moved]] /= 2
        return best, a, b

    every = np.arange(m)
    axis = np.linspace(-limit, limit, 25)
    k = len(axis)
    grid = np.full((k+2, k+2, m), -np.inf)
    for i, j in product(range(k), repeat=2):
        if axis[i]+axis[j] <= 0 or not ordered:
            grid[i+1, j+1] = fit(np.full(m, axis[i]), np.full(m, axis[j]), every)
    inner = grid[1:-1, 1:-1]
    peak = np.isfinite(inner)
    for dx, dy in product((0, 1, 2), repeat=2):
        peak &= inner >= grid[dx:dx+k, dy:dy+k]-1e-9
    height = np.where(peak, inner, -np.inf).reshape(k*k, m)
    order = np.argsort(-height, axis=0, kind='stable')[:starts]
    best, a, b = np.full(m, -np.inf), np.zeros(m), np.zeros(m)
    for cell in order:
        v, x, y = height[cell, every], axis[cell//k].copy(), axis[cell % k].copy()
        v, x, y = climb(v, x, y, np.where(v > height.max(0)-8, .5, 0.), .02)
        up = v > best+1e-9
        best[up], a[up], b[up] = v[up], x[up], y[up]
    best, a, b = climb(best, a, b, np.full(m, .02), 1e-3)
    # Expected positives from positive founders: directional derivative of the log-likelihood.
    v, h = odds(a, b, every)[0], 1e-4
    return t.sum(1)-(total(v+h*t, every)-total(v-h*t, every))/(2*h)


def check(cases=300, h=1e-4):
    """Compare the recursion and the expected number of inherited positives with complete enumeration."""
    rng = np.random.default_rng(1)
    for _ in range(cases):
        n = int(rng.integers(2, 9))
        k, v, t = int(rng.integers(0, n+1)), rng.normal(0, 5, n), rng.integers(0, 5, n)
        sets = [list(c) for c in combinations(range(n), k)]
        w = np.array([np.exp(v[c].sum()) for c in sets])
        f = lambda x: log_symmetric(x[None], np.array([k]))[0]
        assert abs(f(v)-np.log(w.sum())) < 1e-9
        assert abs((f(v+h*t)-f(v-h*t))/(2*h)-(w*[t[c].sum() for c in sets]).sum()/w.sum()) < 1e-5
    print('Constrained likelihood checked by enumeration in', cases, 'cases')


def score(name, panel, v, b):
    v = np.asarray(v, float)
    T, G, U = (b[k].to_numpy(float) for k in ['T', 'G', 'U'])
    over = np.clip(v-T, 0, None)
    # A difference counts when it exceeds half a cell.
    more = lambda x: np.round(x, 6) > .5
    return dict(panel=panel, method=name, units=len(v), total=v.sum(), recorded=T.sum(),
                exceed=more(v-T).mean(), exceed_units=int(more(v-T).sum()), excess=over.sum(), largest_excess=over.max(),
                below=more(G-v).mean(), below_units=int(more(G-v).sum()), above=more(v-U).mean(),
                mean_error=np.abs(v-T).mean(), bias=(v-T).mean())


def main():
    check()
    rows, each = [], []
    units = list(reporters())
    b = pd.concat([bounds(x[None], t[None], z[None], s) for _, _, x, s, t, z in units], ignore_index=True)
    panel = np.array([u[0] for u in units])
    est = {'Family sizes': b.H, 'LineageBounds': b.G,
           'Frequency': [float(frequency(x.sum(), t.sum(), len(x), s.sum())) for _, _, x, s, t, z in units],
           'Parsimony': [parsimony(x, t, z) for _, _, x, s, t, z in units]}
    founders = np.array([len(u[2]) for u in units])
    for name, options in MODELS.items():
        est[name] = np.zeros(len(units))
        for n in np.unique(founders):
            i = np.flatnonzero(founders == n)
            est[name][i] = two_state(b.R.to_numpy()[i], np.array([units[j][4] for j in i]), np.array([units[j][5] for j in i]), **options)
    for k, v in est.items():
        v = np.asarray(v, float)
        rows.append(score(k, 'reporters', v, b))
        for p in ['protein', 'promoter']:
            rows.append(score(k, p, v[panel == p], b[panel == p]))
        each.append(pd.DataFrame(dict(panel=panel, file=[u[1] for u in units], method=k, estimate=v, recorded=b['T'], minimum=b.G, maximum=b.U)))
    a = Atlas()
    X, Y = a.calls()
    link = a.link[a.read]
    n, m = len(a.x), len(link)
    t, z = gather(Y, link, n), gather(~Y, link, n)
    # The coupling comparison uses the 360 endpoints with a transcriptome.
    s = np.bincount(link, minlength=n)
    d = bounds(X, t, z, s)
    use = ((d.R > 0) & (d.P > 0)).to_numpy()
    d = d[use].reset_index(drop=True)
    X, Y, t, z = X[use], Y[use], t[use], z[use]
    est = {'Family sizes': d.H, 'LineageBounds': d.G, 'Frequency': frequency(d.R.to_numpy(), d.P.to_numpy(), n, m),
           **{name: two_state(d.R.to_numpy(), t, z, **options) for name, options in MODELS.items()}}
    c = np.load(HERE/'couplings.npz')
    assert (c['founder'] == a.x.cell.to_numpy(str)).all() and (c['endpoint'] == a.y.cell.to_numpy(str)[a.read]).all()
    # Endpoint mass coupled to negative founders under default LineageOT settings.
    k_ot = c['LineageOT default']
    est['LineageOT'] = (((~X).astype(float)@k_ot)*Y).sum(1)
    for k, v in est.items():
        rows.append(score(k, 'transcriptome', v, d))
    accuracy = pd.DataFrame([dict(method='LineageOT', mass_on_founder=k_ot[link, np.arange(m)].mean(), top_ranked=(k_ot.argmax(0) == link).mean())])
    print(accuracy.round(3).to_string(index=False))
    out = pd.DataFrame(rows)
    print(out[['panel', 'method', 'units', 'total', 'recorded', 'exceed', 'largest_excess', 'below', 'mean_error']].round(3).to_string(index=False))
    genes = pd.DataFrame(dict(gene=a.gene[use], recorded=d['T'], minimum=d.G, maximum=d.U, **{k: est[k] for k in ['Frequency', *MODELS, 'LineageOT']}))
    return {'scores': out, 'reporters': pd.concat(each, ignore_index=True), 'genes': genes, 'ancestor_accuracy': accuracy}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    for name, d in main().items():
        path = HERE/'results'/(name+'.csv')
        if args.write:
            d.to_csv(path, index=False, float_format='%.8g')
        else:
            pd.testing.assert_frame_equal(pd.read_csv(path), d, check_dtype=False, rtol=1e-5, atol=1e-5)
        print('Wrote' if args.write else 'Checked', name, len(d))
