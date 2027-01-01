"""Figure 5. RNA and protein at shared lineage positions, sister lineages and the timing of protein onset."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Figure5'})

M = ROOT/'molecular'
fig = plt.figure(figsize=(WIDTH, 7.74))
p = Pen(fig)
W, Ht = fig.get_size_inches()
grey = '#E1E6ED'

# A. Calls at shared positions in the RNA atlas and three reporter series.
p.head(.02, .02, 'A', 'RNA and protein at the same lineage positions')
p.text(6.94, .105, 'RNA sequencing and reporter imaging in separate embryos', SMALL, 'right')
p.key(.12, .38, [(RNA, 'RNA-positive founder', 1.32), (PROTEIN, 'Protein-positive founder', 1.46),
                 (GAIN, 'Gain from negative founder', 1.63),
                 (INHERIT, 'Positive from positive founder', 1.70), (grey, 'Negative', 0)], 'square')
m = pd.read_csv(M/'common_cells.csv')
q = pd.read_csv(M/'common.csv').set_index(['gene', 'layer'])
m['ord'] = m.branch.map({b: i for i, b in enumerate(BRANCHES)})
m = m.sort_values(['ord', 'founder', 'cell'])
x = m[m.side == 'x'].set_index('cell')
y = m[m.side == 'y']
assert len(x) == 90 and len(y) == 291
xc, wc = 1.22, 1.34
yc, wd = 2.74, 3.00
p.text(xc+wc/2, .64, '90 founders', SMALL, 'center', bold=True)
p.text(yc+wd/2, .64, '291 descendants at the 450-cell landmark', SMALL, 'center', bold=True)
p.text(6.40, .56, 'Gains', SMALL, 'center', bold=True)
p.text(6.12, .72, 'Minimum', SMALL, 'center', bold=True)
p.text(6.70, .72, 'Linked', SMALL, 'center', bold=True)


def strip_positions(start, width, labels):
    """Leave white space between branches without covering any position."""
    gap = .018
    branch_index = np.cumsum(np.r_[0, labels[1:] != labels[:-1]])
    step = (width - gap * branch_index[-1]) / len(labels)
    return start + np.arange(len(labels))*step + gap*branch_index, step


xf, df = strip_positions(xc, wc, x.branch.to_numpy())
xd, dd = strip_positions(yc, wd, y.branch.to_numpy())
for i, g in enumerate(['ZTF-6', 'HLH-2', 'EGL-18']):
    y0 = .92+i*.47
    p.text(.06, y0+.09, g, BASE, bold=True)
    for j, (v, layer, c) in enumerate([(g.lower(), 'RNA', RNA), (g, 'Protein', PROTEIN)]):
        yy = y0+.18*j
        p.text(1.155, yy, layer, SMALL, 'right')
        f = x[v]
        d = y[v].to_numpy()
        z = y.founder.map(f).to_numpy()
        r = q.loc[(g, layer.replace('Protein', 'protein'))]
        colors = np.where(d == 0, grey, np.where(z == 0, GAIN, INHERIT))
        assert (d*(1-z)).sum() == r.recorded
        counts = np.sort(y.loc[d==1, 'founder'].value_counts().to_numpy())[::-1]
        assert int(counts[int(f.sum()):].sum()) == r.certified
        for left, step, dat in [(xf, df, np.where(f == 1, c, grey)), (xd, dd, colors)]:
            for offset, col in zip(left, dat):
                p.box(offset, yy-.07, step+.00035, .14, col)
        p.text(6.12, yy, str(r.certified), SMALL, 'center', bold=True)
        p.text(6.70, yy, str(r.recorded), SMALL, 'center')
    if i != 2:
        p.line([.04, 6.94], [y0+.325, y0+.325], LIGHT, .4)
for b in y.branch.unique():
    ix = np.flatnonzero(y.branch.to_numpy() == b)
    lo, hi = xd[ix.min()], xd[ix.max()]+dd
    p.line([lo+.01, hi-.01], [2.16, 2.16], LINE, .7)
    p.text((lo+hi)*.5, 2.27, b, SMALL, 'center')
p.text(xc+wc/2, 2.25, '100-cell landmark', SMALL, 'center')
p.line([.03, 6.95], [2.42, 2.42], LIGHT, .6)

# B. HLH-2 in the MS branch.
yb = 2.52
p.head(.02, yb, 'B', 'HLH-2 in the MS branch')
r = pd.read_csv(M/'branches.csv').query('gene=="HLH-2" and branch=="MS"').iloc[0]
val = list(map(int, r.counts_ascending.split()))
assert len(val) == r.D == 16 and r.R == 1 and r.margins == sum(val[:-1]) == 17
p.text(.25, yb+.34, 'Positive founders', SMALL, bold=True)
for i, (la, c, n) in enumerate([('RNA', RNA, r.D), ('Protein', PROTEIN, r.R)]):
    yy = yb+.53+i*.18
    p.text(.25, yy, la, SMALL)
    for h in range(16):
        p.dot(1.0+h*.13, yy, .045, c if h >= 16-n else grey)
    p.text(3.06, yy, f'{n} of 16', SMALL)
p.text(.25, yb+.96, 'Positive descendants per family, ranked', SMALL, bold=True)
for h, u in enumerate(val):
    xpos = 1.0+h*.13
    if u == 0:
        p.text(xpos, yb+1.50, '0', SMALL, 'center')
    for j in range(u):
        p.dot(xpos, yb+1.50-.115*j, .045, GAIN if h < 15 else INHERIT)
p.line([.944, 2.873], [yb+1.62, yb+1.62], GAIN, .95)
p.line([2.905, 3.0], [yb+1.62, yb+1.62], INHERIT, 1)
p.text(1.89, yb+1.74, 'At least 17 of 21 are gains', BASE, 'center', bold=True)

# C. Protein gains from RNA-positive founder positions.
p.head(3.50, yb, 'C', 'Protein gains from RNA-positive founders')
r = pd.read_csv(M/'summary.csv').query('rule=="detected 10%"').iloc[0]
p.text(3.73, yb+.34, f'{int(r.profiles)} profiles, {int(r.covered_gains):,} gains with annotated founders', SMALL, bold=True)
for i, (k, t_, c) in enumerate([('margins', 'Separate totals', MID), ('branch_margins', 'Branch totals', GAIN), ('branch_paired', 'Paired within branch', PROTEIN), ('linked', 'Linked reference', NAVY)]):
    x1, yy = 4.86, yb+.56+i*.28
    p.text(x1-.07, yy, t_, SMALL, 'right')
    p.box(x1, yy-.075, 1.52*r[k]/r.linked, .15, c)
    p.text(x1+1.52*r[k]/r.linked+.06, yy, f'{r[k]:,}', SMALL, bold=True)
p.text(3.73, yb+1.74, 'The first three bars show lower bounds.', SMALL)
p.line([.03, 6.95], [yb+1.92, yb+1.92], LIGHT, .6)

# D. Two reporters in the daughters of ABarpaa, with transcripts at the same positions.
yd = yb+2.02
p.head(.02, yd, 'D', 'Sister lineages of ABarpaa')
tr = pd.read_csv(ROOT/'lineage_trees/branch_traces.csv.gz')
lm = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz', usecols=['file', 'side', 'cell', 'founder', 'frame', 'adjusted'])
u = pd.read_csv(M/'sisters.csv')
u = u[(u.parent == 'ABarpaa') & (u.R > 0) & u.gene.isin(['SEM-2', 'IRX-1'])].set_index('gene')
notes = pd.read_csv(ROOT/'atlas/results/rna_mapping.csv').set_index('label')
shade = lambda v: SIGNAL(0 if v < 3.2 else max(.101, min(v / 32, 1.)))
land, end = yd+1.22, yd+2.475
for col, (g, name) in enumerate([('SEM-2', 'SEM-2_SYS115.csv'), ('IRX-1', 'IRX-1_SYS84.csv')]):
    cx = 1.62+2.02*col
    d = tr[tr.file == name]
    k = lm[lm.file == name]
    first, last = int(k[k.side == 'x'].frame.iloc[0]), int(k[k.side == 'y'].frame.iloc[0])
    tree = Lineage(d, first, last)
    z = u.loc[g]
    leaves = [c for c in tree.leaves if c.startswith('ABarpaa')]
    assert len(leaves) == 8
    pos = subtree(tree, 'ABarpaa', cx-.70, cx+.70, leaves)
    birth = int(tree.start['ABarpaaa'])
    # Match the two landmarks across recordings, with linear frame spacing
    # within each recording. The number of frames differs between strains.
    fy = lambda f, a=first, b=last: land+(f-a)*(end-land)/(b+1-a)
    kymograph(p, tree, {c: v for c, v in pos.items() if c != 'ABarpaa'}, fy, shade, lw=2.6)
    p.line([pos['ABarpaaa'], pos['ABarpaap']], [fy(birth), fy(birth)], LINE, .7)
    p.line([cx, cx], [fy(birth)-.06, fy(birth)], LINE, .7)
    p.text(cx, yd+.34, g+' ('+name.split('_')[1].split('.')[0]+')', SMALL, 'center', bold=True)
    calls = k[k.side == 'y'].set_index('cell').adjusted
    founders = k[k.side=='x'].set_index('cell').adjusted
    assert all(founders[c] == 0 for c in ['ABarpaaa', 'ABarpaap'])
    for c in leaves:
        assert calls[c] in (0, 1) and (calls[c] == 1) == (tree.founder(c) == z.founder_gain)
        on = calls[c] == 1
        p.dot(pos[c], fy(last+1)+.05, .036, GAIN if on else 'white', ec=GAIN if on else LINE, lw=.7)
    p.line([cx-.86, cx+.86], [land]*2, INK, .6, z=6, ls=(0, (2, 2)))
    # Transcripts of the same gene among sequenced cells annotated as each sister.
    for f in ['ABarpaaa', 'ABarpaap']:
        side = 'gain' if z.founder_gain == f else 'other'
        assert z['size_'+side] == 4 and z.positive_gain == 4 and z['annotation_'+side] == f
        den = int(notes.loc[f, 'cells'])
        num = int(round(z['rate_'+side]*den))
        p.text(pos[f], yd+.52, f, SMALL, 'center')
        p.box(pos[f]-.30, yd+.64, .36, .09, 'white', MID, .5, z=4)
        p.box(pos[f]-.30, yd+.64, .36*num/den, .09, RNA, z=5)
        p.text(pos[f]+.10, yd+.685, f'{num}/{den}', SMALL)
    if col == 0:
        p.text(.10, yd+.685, 'RNA detected', SMALL)
        p.text(.10, land, '100 cells', SMALL)
        p.text(.10, fy(last+1)+.05, '450 cells', SMALL)
        p.text(.10, yd+.52, 'Founder', SMALL)
ky = end+.32
p.text(.10, ky, 'Protein signal', SMALL)
p.text(1.02, ky, '0', SMALL, 'right')
colorbar(p, 1.07, ky, .90, SIGNAL, h=.085)
p.text(2.02, ky, '≥32', SMALL)
p.dot(2.56, ky, .036, GAIN)
p.text(2.64, ky, 'Gain', SMALL)
p.dot(3.10, ky, .036, 'white', ec=LINE, lw=.7)
p.text(3.18, ky, 'Negative endpoint', SMALL)

# E. Concordance between founder RNA and later protein gain among sisters.
p.head(4.52, yd, 'E', 'RNA and protein gain in sisters')
s = pd.read_csv(M/'sister_summary.csv').query('panel=="positive founders" and subset=="all"').set_index('measure')
ax = axes(fig, 5.52, yd+.50, 1.36, .62)
ax.axvline(.5, c=MID, ls=(0, (2, 2)), lw=.7)
for i, (key, name) in enumerate([('cpm', 'RNA level'), ('rate', 'Detection rate'), ('binary', 'Positive call')]):
    z = s.loc[key]
    assert z.genes == 49 and z.comparisons == 351
    y0 = 2-i
    ax.plot([z.low, z.high], [y0]*2, color=RNA, lw=1.3)
    ax.scatter(z.concordance, y0, s=22, facecolor=RNA, ec='white', lw=.45, zorder=4)
    ax.scatter(z.perm_mean, y0, s=15, marker='s', facecolor=LINE, ec='white', lw=.4, zorder=5)
    ax.text(.445, y0, name, va='center', ha='right', fontsize=SMALL)
ax.set(xlim=(.455, .725), ylim=(-.5, 2.55), xticks=[.5, .6, .7], yticks=[])
ax.spines['left'].set_visible(False)
ax.set_xlabel('Concordance across 49 genes')
p.dot(4.70, yd+.36, .036, RNA)
p.text(4.78, yd+.36, 'Cognate RNA', SMALL)
p.box(5.62, yd+.325, .07, .07, LINE)
p.text(5.74, yd+.36, 'Reassigned RNA', SMALL)

# F. Onset of the protein signal after the founder, by founder RNA.
yf = yd+1.52
p.head(4.52, yf, 'F', 'Protein onset by founder RNA')
t = pd.read_csv(M/'timing.csv').query('panel=="positive founders" and rule=="detected 10%"').iloc[0]
g = pd.read_csv(M/'timing_genes.csv')
assert (int(t.families), int(t.families_rna), int(t.genes), int(t.genes_earlier), int(t.genes_later)) == (1489, 1040, 45, 35, 5)
ax = axes(fig, 4.98, yf+.46, .74, .94)
vals = [100*t.first_rna, 100*t.first_other]
ax.bar([0, 1], vals, width=.62, color=[RNA, 'white'], edgecolor=[RNA, RNA], linewidth=.9)
for i, v in enumerate(vals):
    ax.text(i, v+2.5, f'{v:.1f}', ha='center', va='bottom', fontsize=SMALL)
ax.set(xlim=(-.6, 1.6), ylim=(0, 80), xticks=[0, 1], yticks=[0, 25, 50, 75])
ax.set_xticklabels([f'RNA+\n{int(t.families_rna):,}', f'RNA−\n{int(t.families-t.families_rna):,}'], linespacing=1.05)
ax.set_ylabel('Onset in daughters (%)')
ax = axes(fig, 6.18, yf+.46, .74, .94)
assert len(g) == t.genes and np.allclose([g.delay_rna.mean(), g.delay_other.mean()],
                                        [t.gene_delay_rna, t.gene_delay_other])
for a, b in zip(g.delay_rna, g.delay_other):
    ax.plot([0, 1], [a, b], color=LIGHT, lw=.5, zorder=1)
ax.scatter(np.zeros(len(g)), g.delay_rna, s=7, color=RNA, linewidths=0, zorder=2)
ax.scatter(np.ones(len(g)), g.delay_other, s=7, facecolor='white', edgecolor=RNA, linewidths=.6, zorder=2)
ax.plot([-.22, .22], [t.gene_delay_rna]*2, color=INK, lw=1.4, zorder=3)
ax.plot([.78, 1.22], [t.gene_delay_other]*2, color=INK, lw=1.4, zorder=3)
ax.set(xlim=(-.68, 1.65), ylim=(.9, 3.1), xticks=[0, 1], yticks=[1, 2, 3])
ax.set_xticklabels(['RNA+', 'RNA−'])
ax.set_ylabel('Divisions to onset')
p.text(4.98+.37, yf+.34, '1,489 families', SMALL, 'center')
p.text(6.18+.37, yf+.34, '45 genes', SMALL, 'center')
print(save(fig, 'Figure5', sys.argv[1] if len(sys.argv) > 1 else None))
