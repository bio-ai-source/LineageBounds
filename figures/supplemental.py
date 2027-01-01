"""Supplemental Figures S1 to S7. python supplemental.py [OUTPUT] draws all of them."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Supplement'})

OUT = sys.argv[1] if len(sys.argv) > 1 else None
VIEWS = [('adjusted', 'Primary'), ('raw', 'Raw intensity'), ('low', 'Threshold 2.4'), ('high', 'Threshold 4.0'), ('halves', 'Halves agree'),
         ('three', 'Centered mean'), ('trail', 'Trailing mean'), ('now', 'Single frame')]


def span(ax, q, labels, color, marker):
    """Open and solid markers identify pooled bounds in the same eligible series."""
    assert ((q.H <= q.G) & (q.G <= q['T']) & (q['T'] > 0)).all()
    for i, row in enumerate(q.itertuples()):
        u, v = 100*row.H/row.T, 100*row.G/row.T
        ax.plot([u, v], [i, i], color=MID, lw=1.2, zorder=1)
        ax.scatter(u, i, s=16, marker=marker, facecolors='white', edgecolors=color, linewidths=.9, zorder=3)
        ax.scatter(v, i, s=17, marker=marker, color=color, linewidths=.6, zorder=3)
        ax.text(u-2.5, i, f'{u:.1f}', ha='right', va='center', fontsize=SMALL)
        ax.text(v+2.5, i, f'{v:.1f}', ha='left', va='center', fontsize=SMALL)
    ax.set(xlim=(25, 101), ylim=(len(q)-.4, -.6), yticks=range(len(q)), xticks=[25, 50, 75, 100])
    ax.set_yticklabels([f'{label} ({n})' for label, n in zip(labels, q.series)])
    ax.grid(axis='x', color=PALE, linewidth=.6, zorder=0)
    ax.set_axisbelow(True)


def fig_key(fig, x, y, items):
    W, H = fig.get_size_inches()
    for mk, edge, face, lab, dx in items:
        fig.add_artist(plt.Line2D([x/W], [1-y/H], marker=mk, ms=4.6, mfc=face, mec=edge, mew=1, ls='none'))
        fig.text((x+.10)/W, 1-y/H, lab, fontsize=SMALL, va='center')
        x += dx


def s1():
    fig = plt.figure(figsize=(WIDTH, 2.94))
    d = pd.read_csv(ROOT/'atlas/results/definitions.csv')
    tag(fig, 'A', .02, .02)
    ax = axes(fig, 1.37, .16, 1.99, 2.07)
    q = d[d.R > 0].groupby('view').agg(series=('file', 'size'), H=('H', 'sum'), G=('G', 'sum'), T=('T', 'sum'))
    span(ax, q.loc[[v for v, _ in VIEWS]], [n for _, n in VIEWS], PROTEIN, 'o')
    ax.set_xlabel('Protein gains certified (%)')
    tag(fig, 'B', 3.58, .02)
    ax = axes(fig, 4.90, .16, 1.99, 2.07)
    e = pd.read_csv(ROOT/'epic/epic_summary.csv').query('cohort=="nonzero_R" and level==300').set_index('view')
    names = [('primary', 'Primary'), ('low', '1,500 units'), ('high', '2,500 units'), ('strong', '5,000 units'),
             ('fixed', '2,000 units only'), ('short', 'Three frames'), ('single', 'Single frame'),
             ('blot', 'Blot intensity'), ('global', 'Global intensity'), ('cross', 'Cross intensity')]
    assert set(e.index) == {v for v, _ in names}
    span(ax, e.loc[[v for v, _ in names]], [n for _, n in names], PROMOTER, 's')
    ax.set_xlabel('Promoter gains certified (%)')
    for x, mk, col in [(1.39, 'o', PROTEIN), (4.91, 's', PROMOTER)]:
        fig_key(fig, x, 2.80, [(mk, col, 'white', 'Sizes', .57), (mk, col, col, 'Families with cell states', 0)])
    return save(fig, 'Supplemental_Fig_S1', OUT)


RULES = [('detected 10%', '10% of cells'), ('detected 5%', '5% of cells'), ('detected 20%', '20% of cells'),
         ('at least 25 CPM', '25 CPM'), ('at least 50 CPM', '50 CPM'), ('at least 100 CPM', '100 CPM')]
UP = ['nervous system development', 'neuron projection development', 'axon guidance', 'cell adhesion', 'synapse organization']
STAY = ['ribosome biogenesis', 'mRNA processing', 'RNA splicing', 'cell cycle', 'chromatin organization']


def s2():
    R = ROOT/'transcriptome/results'
    fig = plt.figure(figsize=(WIDTH, 4.75))
    tag(fig, 'A', .02, .02)
    s = pd.read_csv(R/'summary.csv').set_index('rule').loc[[r for r, _ in RULES]]
    ax = axes(fig, .92, .14, 1.62, 1.50)
    for k, col, mk, face in [('share_sizes', MID, 'v', MID), ('share_families', RNA, '^', RNA), ('share_branches', INK, 'D', 'white')]:
        ax.scatter(100*s[k], range(6), s=24, marker=mk, facecolors=face, edgecolors=col, linewidths=1, zorder=3)
    for i, r in enumerate(s.itertuples()):
        ax.plot([100*r.share_sizes, 100*r.share_branches], [i, i], color=LIGHT, lw=1.2, zorder=1)
    ax.set(xlim=(0, 100), ylim=(5.5, -.6), yticks=range(6), xticks=[0, 25, 50, 75, 100])
    ax.set_yticklabels([n for _, n in RULES])
    ax.set_xlabel('Gains certified (%)')
    fig_key(fig, .60, 2.12, [('v', MID, MID, 'Sizes', .62), ('^', RNA, RNA, 'Families', .78), ('D', INK, 'white', '+ branches', 0)])
    tag(fig, 'B', 2.78, .02)
    p = pd.read_csv(R/'processes.csv')
    ax = axes(fig, 4.92, .14, 1.98, 2.85)
    M = np.full((10, 6), np.nan)
    for j, (r, _) in enumerate(RULES):
        for i, m in enumerate(UP+STAY):
            q = p[(p.rule == r) & (p['class'] == ('gained in at least 10 families' if i < 5 else 'no gain required')) & (p.name == m)]
            assert len(q) == 1 and q.fdr.iloc[0] < .05, (r, m)
            M[i, j] = -np.log10(q.fdr.iloc[0])
    for i in range(10):
        for j in range(6):
            y = i+(.35 if i >= 5 else 0)
            a = .10 + .50*M[i, j]/M.max()
            ax.add_patch(plt.Rectangle((j-.48, y-.46), .96, .92, fc=GAIN if i < 5 else INHERIT, alpha=a, lw=0))
            ax.text(j, y, f'{M[i, j]:.1f}', ha='center', va='center', fontsize=SMALL)
    ax.set(xlim=(-.5, 5.5), ylim=(9.9, -.5), xticks=range(6))
    ax.set_yticks([i+(.35 if i >= 5 else 0) for i in range(10)], [m if m.startswith(('mRNA', 'RNA')) else m.capitalize() for m in UP+STAY])
    ax.set_xticklabels([n for _, n in RULES], rotation=60, ha='right', rotation_mode='anchor')
    ax.tick_params(length=0)
    fig.text(4.22/WIDTH, 1-3.89/4.75, r'Enrichment ($-\log_{10}$ FDR)', ha='left', fontsize=BASE)
    for y, col, lab in [(4.08, GAIN, 'Gains in at least 10 families'), (4.29, INHERIT, 'No gain required, at least 20 positives')]:
        fig.add_artist(plt.Rectangle((4.22/WIDTH, 1-(y+.05)/4.75), .11/WIDTH, .10/4.75, fc=col, alpha=.65, ec='none'))
        fig.text(4.39/WIDTH, 1-y/4.75, lab, fontsize=SMALL, va='center')
    for v in ax.spines.values():
        v.set_visible(False)
    tag(fig, 'C', .02, 2.45)
    c = pd.read_csv(R/'capture.csv')
    ax = axes(fig, .62, 2.62, 1.92, 1.62)
    for k, col, mk in [('promoter', PROMOTER, 's'), ('protein', PROTEIN, 'o'), ('transcriptome', RNA, '^')]:
        q = c[c.panel == k]
        ax.plot(100*q.fraction, 100*q.families, color=col, marker=mk, ms=4.2, lw=1.4, clip_on=False)
        ax.plot(100*q.fraction, 100*q.sizes, color=col, lw=1, ls=(0, (2, 2)))
    for j, (lab, mk, col) in enumerate([('Promoter', 's', PROMOTER), ('Protein', 'o', PROTEIN), ('RNA', '^', RNA)]):
        fig_key(fig, 2.82, 2.89+.19*j, [(mk, col, col, lab, 0)])
    for j, (label, ls) in enumerate([('Family states', '-'), ('Sizes', (0, (2, 2)))]):
        y = 3.57 + .19*j
        fig.add_artist(plt.Line2D([2.77/WIDTH, 2.99/WIDTH], [1-y/4.75]*2, color=INK, lw=1.2, ls=ls))
        fig.text(3.05/WIDTH, 1-y/4.75, label, fontsize=SMALL, va='center')
    ax.set(xlim=(0, 100), ylim=(0, 100), xticks=[0, 25, 50, 75, 100], yticks=[0, 25, 50, 75, 100])
    ax.set_xlabel('Endpoints retained (%)')
    ax.set_ylabel('Gains certified (%)')
    return save(fig, 'Supplemental_Fig_S2', OUT)


def s3():
    """Point estimates against the certified minimum of the same gene."""
    fig = plt.figure(figsize=(WIDTH, 4.38))
    g = pd.read_csv(ROOT/'estimators/results/genes.csv')
    hi = 300
    assert len(g) == 7220 and g.drop(columns=['gene']).max().max() <= hi
    f = lambda v: np.sqrt(np.maximum(0.0, np.asarray(v, float)))
    t = np.array([0, 25, 100, 300])
    tag(fig, 'A', .02, .02)
    ax = axes(fig, .56, .14, 1.52, 1.52)
    ax.scatter(f(g.recorded), f(g.minimum), s=3, color=RNA, alpha=.25, linewidths=0, rasterized=True)
    ax.plot([0, f(hi)], [0, f(hi)], color=INK, lw=.8, ls=(0, (3, 2)))
    ax.set(xlim=(-.3, f(hi)), ylim=(-.3, f(hi)), xticks=f(t), yticks=f(t))
    ax.set_xticklabels(t)
    ax.set_yticklabels(t)
    ax.set_xlabel('Linked gains')
    ax.set_ylabel('Certified minimum')
    assert (g.minimum <= g.recorded).all()
    s = pd.read_csv(ROOT/'estimators/results/scores.csv')
    panels = [('Frequency', 'Extrapolation'), ('Two-state model', 'Two-state model'), ('LineageOT', 'LineageOT')]
    for k, (col, lab) in enumerate(panels):
        x = 2.98+1.42*k
        tag(fig, 'BCD'[k], x-.30 if k else x-.60, .02)
        ax = axes(fig, x, .20, 1.10, 1.46)
        low = np.round(g.minimum-g[col], 6) > .5
        counts = s[(s.panel == 'transcriptome') & (s.method == col)].below_units
        assert low.sum() == counts.item()
        ax.scatter(f(g.minimum[~low]), f(g[col][~low]), s=3, color=RNA, alpha=.25, linewidths=0, rasterized=True)
        ax.scatter(f(g.minimum[low]), f(g[col][low]), s=3, color=WRONG, alpha=.45, linewidths=0, rasterized=True)
        ax.plot([0, f(hi)], [0, f(hi)], color=INK, lw=.8, ls=(0, (3, 2)))
        ax.set(xlim=(-.3, f(hi)), ylim=(-.3, f(hi)), xticks=f(t), yticks=f(t))
        ax.set_xticklabels(t)
        ax.set_yticklabels(t if k == 0 else [])
        ax.set_title(lab, fontsize=SMALL, pad=3)
        ax.text(.96, .06, f'{int(low.sum()):,} below', transform=ax.transAxes, ha='right', fontsize=SMALL)
        if k == 0:
            ax.set_ylabel('Estimated gains')
        if k == 1:
            ax.set_xlabel('Certified minimum')
    names = {'Frequency': 'Proportional extrapolation', 'Two-state model': 'Two-state model',
             'Constrained two-state model': 'Two-state model, founder constraint', 'Parsimony': 'Parsimony', 'LineageOT': 'LineageOT'}
    for k, (panel, title, x) in enumerate([('reporters', '160 reporter profiles', 2.02), ('transcriptome', '7,220 genes', 5.48)]):
        tag(fig, 'EF'[k], x-2.00 if k == 0 else x-1.92, 2.24)
        q = s[s.panel == panel].set_index('method')
        order = [m for m in names if m in q.index]
        ax = axes(fig, x, 2.48, 1.38, .31*len(order))
        ax.set_title(title, fontsize=SMALL, pad=4)
        yy = np.arange(len(order))
        from decimal import Decimal, ROUND_HALF_UP
        fmt = lambda x: str(Decimal(repr(float(100*x))).quantize(Decimal('0.1'), ROUND_HALF_UP))
        for i, m in enumerate(order):
            vb, ve = 100*q.below[m], 100*q.exceed[m]
            ax.barh(i-.18, vb, color=WRONG if vb > 0 else LIGHT, height=.33)
            ax.barh(i+.18, ve, color=NAVY if ve > 0 else LIGHT, height=.33)
            ax.text(vb+1.5, i-.18, fmt(q.below[m]), va='center', fontsize=SMALL)
            ax.text(ve+1.5, i+.18, fmt(q.exceed[m]), va='center', fontsize=SMALL)
        ax.set(ylim=(len(order)-.45, -.55), xlim=(0, 64), xticks=[0, 20, 40, 60], yticks=yy)
        ax.set_yticklabels([names[m] for m in order])
        ax.set_xlabel('Profiles or genes (%)')
    W, H = fig.get_size_inches()
    for x0, col, lab in [(1.98, WRONG, 'Below certified minimum'), (3.85, NAVY, 'Above linked gains')]:
        fig.add_artist(plt.Rectangle((x0/W, 1-(4.24+.05)/H), .12/W, .10/H, fc=col, ec='none'))
        fig.text((x0+.17)/W, 1-4.24/H, lab, fontsize=SMALL, va='center')
    # Preserve the resolution of the four high-density point layers in vector exports.
    with plt.rc_context({'savefig.dpi': 600}):
        return save(fig, 'Supplemental_Fig_S3', OUT)


def s4():
    fig = plt.figure(figsize=(WIDTH, 2.67))
    W, H = fig.get_size_inches()
    t = pd.read_csv(ROOT/'organization/totals.csv')
    tag(fig, 'A', .02, .02)
    ax = axes(fig, 1.01, .27, 1.18, 1.68)
    names = [('profile', 'Whole profile'), ('branch', 'Branch'), ('matched', 'Matched blocks')]
    ticks = []
    for k, (panel, col, mk) in enumerate([('protein', PROTEIN, 'o'), ('promoter', PROMOTER, 's')]):
        q = t[(t.panel == panel) & (t.metric == 'linked_mixed')].set_index('scheme')
        assert (q.replicates == 4999).all() and q.observed.nunique() == 1
        y = k*3.6
        ax.plot([q.observed.iloc[0]]*2, [y-.5, y+2.5], color=col, lw=1.1, ls=(0, (3, 2)))
        for key, lab in names:
            ax.scatter(q.loc[key, 'mean'], y, s=17, marker=mk, color=col, zorder=3)
            ticks.append((y, lab))
            y += 1
    ax.set(xlim=(0, 2800), ylim=(6.2, -.64), xticks=[0, 1000, 2000])
    ax.set_xticklabels(['0', '1,000', '2,000'])
    ax.set_yticks([a for a, _ in ticks], [b for _, b in ticks])
    ax.set_xlabel('Mixed families from\nnegative founders', linespacing=1.0)
    fig_key(fig, .22, 2.52, [('o', PROTEIN, PROTEIN, 'Protein', .61), ('s', PROMOTER, PROMOTER, 'Promoter', .68)])
    fig.add_artist(plt.Line2D([1.53/W, 1.71/W], [1-2.52/H]*2, color=INK, lw=1.2, ls=(0, (3, 2))))
    fig.text(1.75/W, 1-2.52/H, 'Linked', fontsize=SMALL, va='center')

    # The two reporter types have coincident counts at some weights.
    # Use separate rows so neither series is obscured.
    tag(fig, 'B', 2.36, .02)
    e = pd.read_csv(ROOT/'organization/concentration_summary.csv')
    ax = axes(fig, 3.16, .27, 1.39, 1.68)
    rows, levels = [], ['anonymous', 'branch', 'counts', 'linked']
    for k, (panel, col) in enumerate([('protein', PROTEIN), ('promoter', PROMOTER)]):
        for i, w in enumerate([2, 2.5, 3]):
            y = 3.6*k + i
            q = e[(e.panel == panel) & (e.weight == w)].set_index('information').loc[levels]
            rows.append((y, f'{panel.capitalize()}   {w:.1f}'))
            for j, value in enumerate(q.passes):
                ax.add_patch(plt.Rectangle((j-.48, y-.465), .96, .93, fc=col, alpha=.10+.48*value/e.passes.max(), lw=0))
                ax.text(j, y, str(value), ha='center', va='center', fontsize=BASE)
    ax.set(xlim=(-.5, 3.5), ylim=(6.2, -.64), xticks=range(4))
    ax.set_yticks([a for a, _ in rows], [b for _, b in rows])
    ax.set_xticklabels(['Total', 'By\nbranch', 'By\nblock', 'Links'], linespacing=1)
    ax.set_xlabel('Founder information')
    ax.set_title('Profiles detected', fontsize=BASE, pad=3)
    ax.tick_params(length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    fig.text(2.84/W, 1-.19/H, 'Weight', fontsize=SMALL, ha='left', va='center')

    tag(fig, 'C', 4.69, .02)
    b = pd.read_csv(ROOT/'barcoding/results/summary.csv')
    ax = axes(fig, 5.62, .27, 1.31, 1.68)
    assert len(b) == 6 and sum(b.log10_evidence > np.log10(6/.05)) == 5
    cutoff = np.log10(len(b)/.05)
    ax.scatter(b.log10_evidence, np.arange(len(b)), s=13, edgecolors=NAVY, linewidth=.8,
               facecolors=np.where(b.log10_evidence > cutoff, NAVY, 'white'), zorder=3)
    for i, v in enumerate(b.log10_evidence):
        ax.text(v+12, i, f'{v:.2f}' if v < 1 else f'{v:.1f}', va='center', fontsize=SMALL)
    ax.set(ylim=(len(b)-.4, -.6), xlim=(-14, 240), xticks=[0, 100, 200], yticks=range(len(b)))
    ax.set_yticklabels([v.capitalize() for v in b.type])
    ax.set_xlabel('log$_{10}$ minimum e-value')
    fig_key(fig, 5.48, 2.52, [('o', NAVY, NAVY, f'Above {cutoff:.2f}', .75),
                                ('o', NAVY, 'white', f'Below {cutoff:.2f}', 0)])
    return save(fig, 'Supplemental_Fig_S4', OUT)


def spread_points(r):
    """Resolve near-ties horizontally without changing the log-ratio or encoding rank."""
    y = np.asarray(r, float)
    x = np.zeros(len(y))
    placed = []
    for i in np.argsort(y, kind='stable'):
        offsets = np.arange(1, len(y)+1)*.069
        for offset in np.r_[0., np.column_stack([offsets, -offsets]).ravel()]:
            if all(((x[j]-offset)/.069)**2+((y[i]-y[j])/.289)**2 >= .999 for j in placed):
                x[i] = offset
                placed.append(i)
                break
    assert np.max(abs(x)) < .47
    return x


def s5():
    fig = plt.figure(figsize=(WIDTH, 4.95))
    s = pd.read_csv(ROOT/'tissue_checks/strata.csv').query('comparator=="somatic" and minutes==60')
    for k, (g, name) in enumerate([('ZTF-6', 'ztf-6'), ('HLH-2', 'hlh-2')]):
        tag(fig, 'AB'[k], .02+1.82*k, .02)
        ax = axes(fig, .52+1.82*k, .14, 1.10, 1.80)
        q = s[s.gene == g]
        assert len(q) == 28 and (q.other_cpm > q.int_cpm).all()
        f = lambda v: np.where(np.asarray(v) < 2, np.asarray(v)/2, 1+np.log10(np.maximum(v, 2)/2))
        for r in q.itertuples():
            ax.plot([0, 1], f([r.int_cpm, r.other_cpm]), color=MID, lw=.6, zorder=1)
        ax.scatter(np.zeros(28), f(q.int_cpm), s=10, color=LINE, zorder=3, linewidths=0)
        ax.scatter(np.ones(28), f(q.other_cpm), s=10, color=INK, zorder=3, linewidths=0)
        t = [0, 2, 10, 100]
        ax.set(xlim=(-.35, 1.35), ylim=(-.12, f([600])[0]), xticks=[0, 1], yticks=f(t))
        ax.set_yticklabels(t)
        ax.set_xticklabels(['Intestine', 'Other\nsomatic'])
        ax.set_ylabel('RNA (CPM)')
        ax.set_xlabel(name, style='italic')
    tag(fig, 'C', 3.74, .02)
    ct = pd.read_csv(ROOT/'tissue_checks/cell_types.csv')
    ax = axes(fig, 4.26, .14, 2.62, 1.80)
    for i, g in enumerate(['ZTF-6', 'HLH-2', 'EGL-18']):
        q = ct[ct.gene == g].sort_values('cell_type')
        r = np.log2((q.other_cpm+1)/(q.int_cpm+1))
        assert len(q) == 33 and (q.other_cpm > q.int_cpm).all()
        ax.scatter(i+spread_points(r), r, s=9, color=RNA, linewidths=0, zorder=3)
        ax.plot([i-.36, i+.36], [r.median()]*2, color=INK, lw=1, zorder=2)
    ax.axhline(0, color=MID, lw=.7, zorder=0)
    ax.set(xlim=(-.55, 2.55), ylim=(-1, 8), xticks=range(3), yticks=[0, 2, 4, 6, 8])
    ax.set_xticklabels(['ztf-6', 'hlh-2', 'egl-18'], style='italic')
    ax.set_ylabel('log$_2$ RNA ratio (type / intestine)')
    tag(fig, 'D', .02, 2.52)
    q = pd.read_csv(ROOT/'atlas/results/rna_genes.csv').query('mode=="main"').sort_values('auc').reset_index(drop=True)
    assert len(q) == 105 and (q.auc > .5).sum() == 95
    ax = axes(fig, .52, 2.64, 6.36, 1.80)
    ax.axhline(.5, color=MID, lw=.7, ls=(0, (3, 2)))
    ax.scatter(q.index+1, q.other, s=9, color='#B5BDC9', linewidths=0)
    ax.scatter(q.index+1, q.auc, s=12, color=PROTEIN, linewidths=0)
    ax.set(xlim=(0, 106), ylim=(0, 1.02), xticks=[1, 25, 50, 75, 105], yticks=[0, .25, .5, .75, 1])
    ax.set_xlabel('Gene rank by cognate RNA AUC')
    ax.set_ylabel('RNA AUC')
    fig_key(fig, 2.96, 4.02, [('o', PROTEIN, PROTEIN, 'Cognate transcript', 1.11),
                                ('o', '#B5BDC9', '#B5BDC9', 'Mean for 264 other transcripts', 0)])
    return save(fig, 'Supplemental_Fig_S5', OUT)


def s6():
    fig = plt.figure(figsize=(WIDTH, 2.55))
    d = pd.read_csv(ROOT/'atlas/results/design_profiles50.csv')
    c = pd.read_csv(ROOT/'comparison/results/protein.csv').query('view=="adjusted" and frame=="all"').set_index('file')
    d = d.join(c[['spec0', 'G', 'T']].rename(columns={'T': 'linked'}), on='file')
    assert len(d) == 70 and (d.spec0 > 0).sum() == 33 and ((d.spec0 > 0) & (d.spec0 <= 50)).sum() == 14
    tag(fig, 'A', .02, .02)
    ax = axes(fig, .52, .14, 1.62, 1.90)
    q = c[c.R > 0]
    assert len(q) == 96 and q.G.sum() == 3918 and q.joint.sum() == 3752 and q.pair.sum() == 3370
    assert ((q.pair <= q.joint) & (q.joint <= q.G)).all()
    f = lambda v: np.sqrt(np.maximum(0.0, np.asarray(v, float)))
    ax.plot([0, f(440)], [0, f(440)], color=MID, lw=.8, ls=(0, (3, 2)), zorder=1)
    ax.scatter(f(q.G), f(q.pair), s=14, facecolors='white', edgecolors=MID, linewidths=.8, zorder=2)
    ax.scatter(f(q.G), f(q.joint), s=12, color=PROTEIN, linewidths=0, zorder=3)
    t = np.array([0, 25, 100, 200, 400])
    ax.set(xlim=(-.5, f(440)), ylim=(-.5, f(440)), xticks=f(t), yticks=f(t))
    ax.set_xticklabels(t)
    ax.set_yticklabels(t)
    ax.set_xlabel('Gains certified by families')
    ax.set_ylabel('Gains certified using pairs')
    ax.legend(handles=[plt.Line2D([], [], marker='o', ls='', ms=4.3, mec=MID, mfc='white', label='Pairs only'),
                       plt.Line2D([], [], marker='o', ls='', ms=4.3, color=PROTEIN, label='Combined')],
              loc='upper left', borderaxespad=.20, handletextpad=.18)
    tag(fig, 'B', 2.32, .02)
    ax = axes(fig, 2.84, .14, 1.62, 1.90)
    q = d[d.spec0 > 0]
    ax.scatter(q.R, q.spec0, s=16, color=PROTEIN, linewidths=0, alpha=.85)
    ax.axhline(50, color=MID, lw=.8, ls=(0, (3, 2)))
    for g, dx, dy, ha in [('HLH-2', 4, 6, 'left'), ('LAG-1', 4, -16, 'left'), ('ZTF-6', 4, -26, 'left')]:
        r = q[q.gene == g].iloc[0]
        ax.scatter(r.R, r.spec0, s=16, edgecolors=INK, facecolors=PROTEIN, linewidths=.6, zorder=4)
        ax.text(r.R+dx, r.spec0+dy, g, fontsize=SMALL, ha=ha)
    ax.set(xlim=(-2, 105), ylim=(0, 460), xticks=[0, 25, 50, 75, 100], yticks=[0, 100, 200, 300, 400])
    ax.set_xlabel('Positive founders')
    ax.set_ylabel('Error-free label budget')
    tag(fig, 'C', 4.66, .02)
    J = pd.read_csv(ROOT/'partial/joint_designs.csv')
    ax = axes(fig, 5.18, .14, 1.62, 1.90)
    for j, col, ls in [(12, MID, '-'), (15, INK, '-'), (18, PROTEIN, (0, (4, 1.5))), (20, NAVY, (0, (1, 1.2)))]:
        v = J[(J.J == j) & (J.K == 45)].sort_values('k')
        assert v.k.tolist() == list(range(91)) and v.den.eq(20).all()
        ax.plot(v.k, 100*v.joint_power, color=col, lw=1.2, ls=ls)
    for j, x, y in [(12, 15, 88), (15, 36, 89), (18, 46, 45), (20, 80, 41)]:
        ax.text(x, y, f'$J$={j}', fontsize=SMALL, ha='center')
    ax.set(xlim=(0, 90), ylim=(0, 103), xticks=[0, 30, 60, 90], yticks=[0, 25, 50, 75, 100])
    ax.set_xlabel('Labels, partial HLH-2 record')
    ax.set_ylabel('Power (%)')
    return save(fig, 'Supplemental_Fig_S6', OUT)


def s7():
    fig = plt.figure(figsize=(WIDTH, 2.75))
    d = pd.read_csv(ROOT/'systems/cells.csv.gz')
    e = d[(d.study == 'ES cells') & (d.arm == 'RA')]
    x0 = .52
    field_counts = pd.read_csv(ROOT/'systems/results/fields.csv').query('arm=="RA"').set_index('field')
    for k, (field, title) in enumerate([('171023LS12', 'experiment 1'), ('171027LS11', 'experiment 2')]):
        tag(fig, 'AB'[k], x0-.50, .02)
        v = e[e.field == field]
        x, y = v[v.side == 'x'], v[v.side == 'y']
        free = int((x.value != 1).sum())
        t = np.sort(y[y.value == 0].groupby('founder').size().to_numpy())[::-1]
        w = [1.20, 1.90][k]
        ax = axes(fig, x0, .14, w, 1.85)
        ax.bar(np.arange(1, len(t)+1), t, width=.78, color=[INHERIT if i < free else GAIN for i in range(len(t))], linewidth=0)
        ax.set(xlim=(.2, len(t)+.8), ylim=(0, 42), yticks=[0, 20, 40], xticks=[1, free, len(t)])
        ax.set_xlabel(f'Family rank, {title}')
        ax.set_ylabel('NANOG-low cells' if k == 0 else '')
        lost = int(t[free:].sum())
        assert lost == [38, 126][k] == field_counts.loc[field, 'families'] and free == [13, 20][k]
        ax.text(len(t)+.7, 30, f'At least\n{lost} losses', ha='right', va='center', fontsize=SMALL, linespacing=1.1)
        x0 += w+.72
    s = pd.read_csv(ROOT/'systems/results/summary.csv').set_index('arm')
    tag(fig, 'C', 4.42, .02)
    ax = axes(fig, 5.42, .14, 1.45, 1.85)
    rows = [('RA', 'Retinoic acid'), ('SerumLIF', 'Serum and LIF'), ('Meso', 'Mesoderm'), ('cisplatin', 'HCT116, p53')]
    for i, (a, lab) in enumerate(rows):
        r = s.loc[a]
        for j, (kk, col) in enumerate([('sizes', LIGHT), ('occupied', MID), ('families', GAIN), ('recorded', NAVY)]):
            ax.barh(i-.30+.20*j, r[kk], height=.18, color=col, linewidth=0)
    ax.set(ylim=(3.6, -.6), xlim=(0, 400), yticks=range(4), xticks=[0, 200, 400])
    ax.set_yticklabels([b for _, b in rows])
    ax.set_xlabel('State changes')
    W, H = fig.get_size_inches()
    for y, col, lab in [(2.41, INHERIT, 'Low endpoints covered by low or unresolved founders'),
                        (2.60, GAIN, 'Losses in a minimizing assignment')]:
        fig.add_artist(plt.Rectangle((.40/W, 1-(y+.05)/H), .10/W, .10/H, fc=col, ec='none'))
        fig.text(.55/W, 1-y/H, lab, fontsize=SMALL, va='center')
    for x, y, lab, col in [(4.20, 2.41, 'Sizes', LIGHT), (5.35, 2.41, 'Sizes + family count', MID),
                           (4.20, 2.60, 'Family states', GAIN), (5.35, 2.60, 'Linked', NAVY)]:
        fig.add_artist(plt.Rectangle((x/W, 1-(y+.05)/H), .10/W, .10/H, fc=col, ec='none'))
        fig.text((x+.14)/W, 1-y/H, lab, fontsize=SMALL, va='center')
    return save(fig, 'Supplemental_Fig_S7', OUT)


if __name__ == '__main__':
    for draw in (s1, s2, s3, s4, s5, s6, s7):
        print(draw())
        plt.close('all')
