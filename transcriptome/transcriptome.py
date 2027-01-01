"""Transcriptome-wide gain bounds on the C. elegans reference lineage.

Expression states come from the lineage annotations of GSE126954 at the cells present
at the 100- and 450-cell landmarks in most of the 290 protein-reporter series.
Anonymous bounds use only the terminal families and the state of each gene, positive or negative.
Run with --write to refresh results/. The default recomputes and compares.
"""
from pathlib import Path
import argparse, sys
import numpy as np, pandas as pd
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT/'atlas'))
from profiles import branch

SPECIAL = {'Z2': 'P4', 'Z3': 'P4', 'P4': 'P3', 'D': 'P3', 'P3': 'P2', 'C': 'P2', 'MS': 'EMS', 'E': 'EMS'}
RULES = {'detected 10%': ('rate', .10), 'detected 5%': ('rate', .05), 'detected 20%': ('rate', .20),
         'at least 25 CPM': ('cpm', 25), 'at least 50 CPM': ('cpm', 50), 'at least 100 CPM': ('cpm', 100)}
EDGES = [0, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1]


def parent(c):
    return SPECIAL.get(c, c[:-1])


def landmarks():
    """Cells present at each landmark in more than half of the series, with their founder."""
    d = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz', usecols=['file', 'side', 'cell'])
    n = d.file.nunique()
    cut = {s: sorted(c for c, k in q.cell.value_counts().items() if 2*k > n) for s, q in d.groupby('side')}
    start = set(cut['x'])

    def root(c):
        while c not in start:
            c = parent(c)
        return c
    founders = [root(c) for c in cut['y']]
    m = pd.read_csv(ROOT/'atlas/results/rna_mapping.csv', keep_default_na=False)
    options = {}
    for r in m[(m.cells >= 10) & (m.matches != '')].itertuples():
        names = r.matches.split()
        for c in names:
            options.setdefault(c, []).append((len(names), r.label))
    # The most specific annotation represents a cell.
    label = lambda c: min(options[c])[1] if c in options else ''
    rows = [dict(side='x', cell=c, founder=c) for c in cut['x']]
    rows += [dict(side='y', cell=c, founder=f) for c, f in zip(cut['y'], founders)]
    out = pd.DataFrame(rows)
    out['branch'] = out.founder.map(branch)
    out['annotation'] = out.cell.map(label)
    return out


class Atlas:
    def __init__(self):
        z = np.load(HERE/'inputs/lineage_counts.npz')
        from scipy.sparse import csr_matrix
        shape = (len(z['gene']), len(z['labels']))
        self.umi = csr_matrix((z['umi'], z['indices'], z['indptr']), shape=shape).toarray()
        self.detected = csr_matrix((z['detected'], z['indices'], z['indptr']), shape=shape).toarray()
        self.cells, self.depth, self.time = z['cells'], z['depth'], z['time']
        self.gene, self.gene_id = z['gene'], z['gene_id']
        self.index = {l: i for i, l in enumerate(z['labels'])}
        lm = landmarks()
        x, y = lm[lm.side == 'x'], lm[lm.side == 'y']
        keep = x.annotation.ne('')
        self.x = x[keep].reset_index(drop=True)
        self.y = y[y.founder.isin(self.x.cell)].reset_index(drop=True)
        self.lm = lm
        self.link = pd.Index(self.x.cell).get_indexer(self.y.founder)
        self.sizes = np.bincount(self.link, minlength=len(self.x))
        self.read = np.flatnonzero(self.y.annotation.ne(''))

    def calls(self, rule='detected 10%'):
        kind, cut = RULES[rule]
        on = self.detected >= 3
        on &= (self.detected >= cut*self.cells) if kind == 'rate' else (self.umi*1e6 >= cut*self.depth)
        ix = [self.index[a] for a in self.x.annotation]
        iy = [self.index[a] for a in self.y.annotation.iloc[self.read]]
        return on[:, ix], on[:, iy]


def gather(Y, link, n):
    t = np.zeros((Y.shape[0], n), np.int32)
    for j, f in enumerate(link):
        t[:, f] += Y[:, j]
    return t


def bounds(X, t, z, sizes):
    """Vectorized sharp counts. X: founder states, t and z: positive and negative counts per family."""
    g = np.arange(len(t))
    R, P, A = X.sum(1), t.sum(1), (t > 0).sum(1)
    top = np.concatenate([np.zeros((len(t), 1), int), np.sort(t, 1)[:, ::-1].cumsum(1)], 1)
    low = np.concatenate([np.zeros((len(t), 1), int), np.sort(t, 1).cumsum(1)], 1)
    room = np.r_[0, np.cumsum(np.sort(sizes)[::-1])]
    H = np.maximum(0, P-room[R])
    mixed = (t > 0) & (z > 0)
    return pd.DataFrame(dict(R=R, P=P, A=A, H=H, HA=np.maximum(H, A-R).clip(0), G=P-top[g, R], U=P-low[g, R],
                             T=(t*~X).sum(1), L1=np.maximum(0, A-R), families=((t > 0) & ~X).sum(1),
                             mixed_min=np.maximum(0, mixed.sum(1)-R), linked_mixed=(mixed & ~X).sum(1)))


def by_branch(lab, X, t, sizes):
    """Minima for sizes and for families with cell states when both landmarks carry branch labels."""
    H, G = np.zeros(len(t), int), np.zeros(len(t), int)
    for b in sorted(set(lab)):
        k = lab == b
        v = bounds(X[:, k], t[:, k], t[:, k]*0, sizes[k])
        H += v.H.to_numpy()
        G += v.G.to_numpy()
    return H, G


def table(a, rule):
    X, Y = a.calls(rule)
    link = a.link[a.read]
    t = gather(Y, link, len(a.x))
    z = gather(~Y, link, len(a.x))
    d = bounds(X, t, z, a.sizes)
    d['branches_H'], d['branches_G'] = by_branch(a.x.branch.to_numpy(), X, t, a.sizes)
    assert (d.H <= d.branches_H).all() and (d.branches_H <= d.branches_G).all()
    assert (d.H <= d.HA).all() and (d.HA <= d.G).all() and (d.G <= d.branches_G).all()
    assert (d.branches_G <= d['T']).all() and (d['T'] <= d.U).all() and (d.L1 <= d.families).all()
    d.insert(0, 'gene_id', a.gene_id)
    d.insert(0, 'gene', a.gene)
    return d, X, t


def summarize(d, rule):
    q = d[(d.R > 0) & (d.P > 0)]
    s = {k: int(q[k].sum()) for k in ['P', 'H', 'HA', 'branches_H', 'G', 'branches_G', 'T', 'U', 'L1', 'families', 'mixed_min', 'linked_mixed']}
    return dict(rule=rule, genes=len(q), absent_at_start=int(((d.R == 0) & (d.P > 0)).sum()), **s,
                share_sizes=s['H']/s['T'], share_occupied=s['HA']/s['T'], share_families=s['G']/s['T'],
                share_branches=s['branches_G']/s['T'], first_excluded=int(((q.H == 0) & (q.G > 0)).sum()),
                zero=int((q.G == 0).sum()), ten_families=int((q.L1 >= 10).sum()), twenty_families=int((q.L1 >= 20).sum()))


def reporters(named=False):
    """Founder calls and family counts of the 160 reporter profiles with positive founders."""
    a = pd.read_csv(ROOT/'atlas/results/family_map.csv').assign(panel='protein')
    b = pd.read_csv(ROOT/'epic/epic_families.csv.gz').query('level==300 and cohort=="promoter"')
    b = b.rename(columns={'x': 'call', 'positives': 'positive'}).assign(panel='promoter')
    b['negative'] = b['size']-b.positive
    cols = ['panel', 'file', 'founder', 'call', 'size', 'positive', 'negative']
    for (panel, f), q in pd.concat([a[cols], b[cols]]).groupby(['panel', 'file'], sort=False):
        if (q.call != 0).any():
            v = (panel, f, q.call.to_numpy() != 0, q['size'].to_numpy(), q.positive.to_numpy(), q.negative.to_numpy())
            yield v+(q.founder.map(branch).to_numpy(str),) if named else v


def reporter_bounds():
    rows = []
    for panel, f, x, s, t, z, b in reporters(named=True):
        h, g = by_branch(b, x[None], t[None], s)
        rows.append(dict(panel=panel, file=f, N=len(x), M=int(s.sum()), **bounds(x[None], t[None], z[None], s).iloc[0].to_dict(), branches_H=h[0], branches_G=g[0]))
    return pd.DataFrame(rows)


def ladder(d, rep):
    """Share of recorded gains certified by successively richer lineage records."""
    rows = []
    for panel, q in [('transcriptome', d[(d.R > 0) & (d.P > 0)])]+list(rep.groupby('panel')):
        for record, k in [('sizes', 'H'), ('occupied', 'HA'), ('branch_sizes', 'branches_H'), ('families', 'G'), ('branches', 'branches_G')]:
            rows.append(dict(panel=panel, units=len(q), record=record, certified=int(q[k].sum()), recorded=int(q['T'].sum()), share=q[k].sum()/q['T'].sum()))
    return pd.DataFrame(rows)


def ranges(d, n, rep):
    """Share of recorded gains certified, by the fraction of founders already positive."""
    q = d[(d.R > 0) & (d.P > 0)].assign(panel='transcriptome', fraction=lambda v: v.R/n)
    r = rep.assign(fraction=rep.R/rep.N)
    rows = []
    for panel, v in pd.concat([q, r]).groupby('panel'):
        edges = EDGES if panel == 'transcriptome' else [0, .05, .1, .2, .3, .5, 1]
        for iv, w in v.groupby(pd.cut(v.fraction, edges), observed=True):
            rows.append(dict(panel=panel, low=iv.left, high=iv.right, units=len(w), mean_fraction=w.fraction.mean(),
                             **{k: int(w[k].sum()) for k in ['H', 'HA', 'G', 'T']}))
    out = pd.DataFrame(rows)
    out['sizes'], out['families'] = out.H/out['T'], out.G/out['T']
    return out


def capture(a, X, Y, rep_draws=20, seed=8126):
    """Recompute the bounds after sampling a fraction of the terminal cells of every family."""
    rng = np.random.default_rng(seed)
    rows = []
    genes = (X.sum(1) > 0) & (gather(Y, a.link[a.read], len(a.x)).sum(1) > 0)
    units = list(reporters())
    pos = np.full(len(a.y), -1)
    pos[a.read] = np.arange(len(a.read))
    for f in [.1, .25, .5, .75, 1.]:
        for i in range(rep_draws if f < 1 else 1):
            m = len(a.y)
            pick = rng.permutation(m)[:round(f*m)]
            s = np.bincount(a.link[pick], minlength=len(a.x))
            r = pick[pos[pick] >= 0]
            t = gather(Y[genes][:, pos[r]], a.link[r], len(a.x))
            b = bounds(X[genes], t, t*0, s)
            assert (b.G <= b['T']).all()
            rows.append(dict(panel='transcriptome', fraction=f, draw=i, H=b.H.sum(), G=b.G.sum(), T=b['T'].sum()))
            tot = {}
            for panel, _, x, s0, t0, z0 in units:
                n = len(x)
                own = np.repeat(np.arange(n), s0)
                on = np.concatenate([np.arange(k) < u for k, u in zip(s0, t0)])
                p = rng.permutation(len(own))[:round(f*len(own))]
                b = bounds(x[None], np.bincount(own[p][on[p]], minlength=n)[None], np.zeros((1, n), int), np.bincount(own[p], minlength=n)).iloc[0]
                v = tot.setdefault(panel, np.zeros(3, int))
                v += [b.H, b.G, b['T']]
            rows += [dict(panel=k, fraction=f, draw=i, H=v[0], G=v[1], T=v[2]) for k, v in tot.items()]
    d = pd.DataFrame(rows)
    d['sizes'], d['families'] = d.H/d['T'], d.G/d['T']
    return d.groupby(['panel', 'fraction']).agg(draws=('draw', 'size'), sizes=('sizes', 'mean'), families=('families', 'mean'),
                                                families_sd=('families', 'std')).reset_index()


def enrichment(d, choose):
    """One-sided hypergeometric tests against all genes positive in a founder and in an endpoint."""
    q = d[(d.R > 0) & (d.P > 0)]
    go = pd.read_csv(HERE/'inputs/go_process.csv.gz')
    go = go[go.gene_id.isin(q.gene_id)]
    background = set(go.gene_id)
    chosen = background & set(q.gene_id[choose(q)])
    n = go.groupby('term').gene_id.agg(K='size', k=lambda v: v.isin(chosen).sum()).query('20<=K<=600').reset_index()
    n['p'] = hypergeom.sf(n.k-1, len(background), n.K, len(chosen))
    n = n.sort_values(['p', 'term']).reset_index(drop=True)
    n['fdr'] = (n.p*len(n)/(n.index+1))[::-1].cummin()[::-1].clip(upper=1)
    n['fold'] = (n.k/len(chosen))/(n.K/len(background))
    n['chosen'], n['background'] = len(chosen), len(background)
    return n.merge(pd.read_csv(HERE/'inputs/go_terms.csv')[['term', 'name']], on='term', how='left')


DIFFERENTIATION = ['nervous system development', 'neuron projection development', 'axon guidance', 'cell adhesion', 'synapse organization']


def rankings(d, n, m):
    """Enrichment in gene groups defined without the bounds: genes with a positive proportional
    estimate of gains, genes with the most positive endpoints and genes with the fewest positive
    founders. The last two groups are as large as the group with certified gains in at least ten
    families, or larger where values are tied."""
    q = d[(d.R > 0) & (d.P > 0)]
    size = int((q.L1 >= 10).sum())
    groups = {'certified gains in at least 10 families': q.L1 >= 10,
              'positive proportional estimate': q.P > q.R*m/n,
              'most positive endpoints': q.P >= q.P.nlargest(size).iloc[-1],
              'fewest positive founders': q.R <= q.R.nsmallest(size).iloc[-1]}
    rows = []
    for name, keep in groups.items():
        genes = set(q.gene_id[keep])
        e = enrichment(d, lambda q: q.gene_id.isin(genes))
        for r in e[e.name.isin(DIFFERENTIATION)].itertuples():
            rows.append(dict(group=name, genes=len(genes), annotated=r.chosen, terms=int((e.fdr < .05).sum()), name=r.name, k=r.k, K=r.K, fdr=r.fdr))
    return pd.DataFrame(rows)


MAP = ['cki-1', 'ajm-1', 'egl-46', 'ref-2', 'unc-86', 'elt-6', 'dpy-7', 'lin-39', 'mab-5', 'myo-3', 'vab-2', 'vab-1', 'elt-2', 'ztf-6', 'cdk-1', 'rps-1']


def activation(a, X, t, d):
    """State of every founder family for selected genes (families in lineage order)."""
    order = {'AB': 0, 'MS': 1, 'E': 2, 'C': 3, 'D': 4, 'Z': 5}
    rows = []
    for g in MAP:
        i = int(np.flatnonzero(a.gene == g).item())
        for j, c in enumerate(a.x.cell):
            state = ('inherited' if t[i, j] else 'lost') if X[i, j] else ('gained' if t[i, j] else 'none')
            rows.append(dict(gene=g, founder=c, branch=a.x.branch[j], size=int(a.sizes[j]), positive=int(t[i, j]), state=state,
                             certified=int(d.L1[i]), recorded=int(d.families[i])))
    out = pd.DataFrame(rows)
    key = out.founder.map(lambda c: (order[c[:2] if c[:2] in order else c[0]], c.replace('l', 'a').replace('r', 'p'), c))
    return out.assign(rank=out.groupby('gene').founder.transform(lambda v: key[v.index].rank().astype(int)))


CLASSES = {'gained in at least 10 families': lambda q: q.L1 >= 10,
           'no gain required': lambda q: (q.G == 0) & (q.P >= 20)}


def main():
    a = Atlas()
    out = {'landmarks': a.lm}
    summary, sets = [], []
    for rule in RULES:
        d, X, t = table(a, rule)
        summary.append(summarize(d, rule))
        for name, choose in CLASSES.items():
            e = enrichment(d, choose)
            e.insert(0, 'class', name)
            e.insert(0, 'rule', rule)
            sets.append(e if rule == 'detected 10%' else e[e.fdr < .05])
        if rule == 'detected 10%':
            primary = d[d.P+d.R > 0].reset_index(drop=True)
            Xp, Yp = a.calls(rule)
            out['activation'] = activation(a, X, t, d)
            out['rankings'] = rankings(d, len(a.x), len(a.read))
    out['genes'] = primary
    out['summary'] = pd.DataFrame(summary)
    out['processes'] = pd.concat(sets, ignore_index=True)
    rep = reporter_bounds()
    out['reporters'] = rep
    out['ladder'] = ladder(primary, rep)
    assert rep.groupby('panel')[['branches_H', 'branches_G']].sum().loc['protein'].tolist() == [4181, 4521]
    out['range'] = ranges(primary, len(a.x), rep)
    out['capture'] = capture(a, Xp, Yp)
    assert rep.groupby('panel')[['H', 'G', 'T']].sum().loc['protein'].tolist() == [3188, 3918, 5120]
    assert rep.groupby('panel')[['H', 'G', 'T']].sum().loc['promoter'].tolist() == [4571, 4787, 5475]
    print('Families', len(a.x), 'endpoints', len(a.y), 'with RNA', len(a.read), 'annotations', a.y.annotation.iloc[a.read].nunique())
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    for name, d in main().items():
        path = HERE/'results'/(name+'.csv')
        if args.write:
            d.to_csv(path, index=False, float_format='%.10g')
        else:
            pd.testing.assert_frame_equal(pd.read_csv(path, keep_default_na=False), d.fillna(''), check_dtype=False, rtol=1e-8, atol=1e-12)
        print('Wrote' if args.write else 'Checked', name, len(d))
