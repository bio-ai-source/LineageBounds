"""Figure 2. Anonymous families certify gains in embryos and in barcoded hematopoietic clones.

A to E use the recorded lineage only for the colors of A and for the linked counts.
F is a schematic of the barcoding experiment of Weinreb et al. (2020).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Figure2'})

fig = plt.figure(figsize=(WIDTH, 7.98))
p = Pen(fig)
W, Ht = fig.get_size_inches()
fam = pd.read_csv(ROOT/'atlas/results/family_map.csv')

# A. PAL-1 recording.
p.head(.02, .02, 'A', 'PAL-1 (Caudal) protein reporter, strain RW10993')
tree, calls, origin = load_tree('PAL-1_RW10993.csv')
ax = axes(fig, .66, .27, 6.12, 1.62)
assert set(origin)==set(tree.leaves) and set(calls.values()) <= {0, 1}
assert (len(calls), len(origin), sum(calls.values())) == (100, 456, 10)
n = pd.Series(origin).value_counts()
assert (n['i'], n['g']) == (24, 23)

# The same founder can span both sides of the landmark. Split each positive
# interval at that frame, regardless of the founder's birth or division time.
# Only cells with recorded signal are drawn (the movie starts at four cells).
first, last = tree.first, tree.second
seg = {k: [] for k in 'neig'}
for c, x in tree.x.items():
    if c not in tree.signal:
        continue
    kids = tree.children.get(c, [])
    if kids:
        seg['n'].append([(tree.x[kids[0]], tree.stop[c]+1), (tree.x[kids[-1]], tree.stop[c]+1)])
    for a, b, on in tree.segments(c):
        if not on:
            seg['n'].append([(x,a), (x,b)])
            continue
        if a < first:
            seg['e'].append([(x,a), (x,min(first,b))])
        if b > first:
            state = 'i' if calls[tree.founder(c)] else 'g'
            seg[state].append([(x,max(first,a)), (x,b)])
assert max(b[1] for a,b in seg['e']) <= first
assert min(a[1] for k in 'ig' for a,b in seg[k]) >= first
for k, color in [('n', '#C3CBD5'), ('e', EARLY), ('i', INHERIT), ('g', GAIN)]:
    ax.add_collection(LineCollection(seg[k], colors=color, linewidths=.45 if k=='n' else .82,
                                     capstyle='butt', zorder=1+(k!='n')))
    if k!='e':
        marks = [[(tree.x[c], last+5), (tree.x[c], last+17)] for c in tree.leaves if origin[c]==k]
        ax.add_collection(LineCollection(marks, colors=color, linewidths=.95, capstyle='butt'))
ax.set(xlim=(-2, len(origin)+1), ylim=(last+36, -2))
ax.axis('off')
ax.axhline(first, color=INK, lw=.6, ls=(0, (2, 2)), zorder=5)
for y, label in [(first, '100 cells'), (last+11, '456 cells')]:
    ax.text(-7, y, label, ha='right', va='center', fontsize=SMALL, clip_on=False)
branches = np.array([branch(c) for c in tree.leaves])
for name in BRANCHES:
    idx = np.flatnonzero(branches==name)
    if len(idx):
        assert len(idx)==idx[-1]-idx[0]+1
        ax.plot([idx[0]-.2, idx[-1]+.2], [last+24]*2, color=LINE, lw=.8,
                solid_capstyle='butt', clip_on=False)
        ax.text(idx.mean(), last+28, name, ha='left' if name=='P4' else 'center', va='top',
                fontsize=SMALL, clip_on=False)
p.key(.27, 2.13, [(EARLY, 'Positive before 100 cells', 1.52),
                 (INHERIT, 'Positive, founder positive', 1.55),
                 (GAIN, 'Positive, founder negative', 1.62),
                 ('#C3CBD5', 'Below threshold', 0)], 'line')

# B. Anonymous PAL-1 families.
yb = 2.40
p.head(.02, yb, 'B', 'PAL-1 families ranked by positive count')
q = fam[(fam.file == 'PAL-1_RW10993.csv') & (fam.positive > 0)].sort_values(['positive', 'size'], ascending=False).reset_index()
ax = axes(fig, .22, yb+.30, 3.05, .78)
gap = .7
xs = [i+(gap if i >= 10 else 0) for i in range(len(q))]
for x_, (s, pos) in zip(xs, q[['size', 'positive']].to_numpy()):
    col = INHERIT if x_ < 10 else GAIN
    ax.scatter([x_]*s, np.arange(s), s=44, c=[col if j < pos else NEG for j in range(s)], linewidths=0)
ax.set(xlim=(-.6, xs[-1]+.6), ylim=(-.6, 4.6))
ax.axis('off')
assert len(q)==19 and q.positive[:10].sum() == 32 and q.positive[10:].sum() == 15
assert (q.positive+q.negative == q['size']).all()
for a, b, col, t1 in [(xs[0], xs[9], INHERIT, '10 positive founders\nexplain at most 32'), (xs[10], xs[-1], GAIN, 'At least 15 gains\nin ≥9 families')]:
    ax.plot([a-.42, a-.42, b+.42, b+.42], [-.65, -1.0, -1.0, -.65], color=col, lw=1.1, clip_on=False)
    ax.text((a+b)/2, -1.25, t1, ha='center', va='top', fontsize=SMALL, linespacing=1.15)

# C. HLH-2 families.
p.head(3.56, yb, 'C', 'HLH-2 families ranked by positive count')
v = np.sort(fam.loc[(fam.file == 'HLH-2_SYS1049.csv') & (fam.positive > 0), 'positive'])[::-1]
assert len(v) == 67 and v[:40].sum() == 175 and v[40:].sum() == 43
ax = axes(fig, 4.02, yb+.34, 2.90, .98)
ax.bar(np.arange(1, 68), v, width=.78, color=[INHERIT]*40+[GAIN]*27, linewidth=0)
ax.set(xlim=(.2, 67.8), ylim=(0, 8.3), yticks=[0, 4, 8], xticks=[1, 20, 40, 67])
ax.set_ylabel('Positive cells')
ax.set_xlabel('Family rank')
assert sum(fam.loc[fam.file == 'HLH-2_SYS1049.csv', 'call']) == 40
ax.text(22, 7.3, '40 positive founders\nexplain at most 175', ha='center', va='center', fontsize=SMALL, linespacing=1.15)
ax.text(54, 5.6, 'At least 43 gains\nin ≥27 families', ha='center', va='center', fontsize=SMALL, linespacing=1.15)

# D. Share of linked gains certified by each record.
yd = 4.10
p.head(.02, yd, 'D', 'Gains certified')
L = pd.read_csv(ROOT/'transcriptome/results/ladder.csv')
ax = axes(fig, 1.22, yd+.32, 1.20, 1.00)
rows = [('sizes', 'Family sizes'), ('occupied', 'Sizes + occupancy'), ('branch_sizes', 'Sizes + branches'),
        ('families', 'Family states'), ('branches', 'States + branches')]
for name, col, mk in [('transcriptome', RNA, '^'), ('protein', PROTEIN, 'o'), ('promoter', PROMOTER, 's')]:
    u = 100*L[L.panel == name].set_index('record').share
    level = np.arange(len(rows), dtype=float)
    # Slight vertical offsets keep the two reporter marks distinct.
    level += {'transcriptome': 0, 'protein': -.075, 'promoter': .075}[name]
    ax.plot([u[k] for k, _ in rows], level, color=col, marker=mk, ms=4.1, ls='none', clip_on=False)
ax.set(xlim=(0, 100), ylim=(4.45, -.45), yticks=range(len(rows)), xticks=[0, 50, 100])
ax.set_axisbelow(True)
ax.grid(axis='y', color=PALE, lw=.65)
ax.set_yticklabels([k for _, k in rows])
ax.set_xlabel('Share of linked gains (%)')
for x, col, mk, lab in [(.10, RNA, '^', 'RNA'), (.58, PROTEIN, 'o', 'Protein'), (1.24, PROMOTER, 's', 'Promoter')]:
    fig.add_artist(plt.Line2D([(x+.05)/W], [1-(yd+1.84)/Ht], color=col, marker=mk, ms=4.2, ls='none'))
    p.text(x+.13, yd+1.84, lab, SMALL)

# E. Contributing families.
p.head(2.66, yd, 'E', 'Families with gains')
R = pd.read_csv(ROOT/'transcriptome/results/reporters.csv')
ax = axes(fig, 3.16, yd+.32, 1.00, 1.00)
ax.plot([0, 100], [0, 100], color=MID, lw=.8, ls=(0, (3, 2)), zorder=1)
for name, col, mk in [('protein', PROTEIN, 'o'), ('promoter', PROMOTER, 's')]:
    u = R[R.panel == name]
    ax.scatter(u.families, u.L1, s=11, marker=mk, c=col, edgecolors='white', linewidths=.35, zorder=2)
ax.set(xlim=(-3, 100), ylim=(-3, 100), xticks=[0, 50, 100], yticks=[0, 50, 100])
ax.set_xlabel('Linked count')
ax.set_ylabel('Certified minimum')
s = R.groupby('panel')[['L1', 'families']].sum()
assert tuple(s.loc['protein']) == (1416, 1610) and tuple(s.loc['promoter']) == (1945, 1953)
for y, col, mk, lab in [(1.70, PROTEIN, 'o', 'Protein, 1,416 of 1,610'), (1.84, PROMOTER, 's', 'Promoter, 1,945 of 1,953')]:
    fig.add_artist(plt.Line2D([2.74/W], [1-(yd+y)/Ht], color=col, marker=mk, ms=4.2, ls='none'))
    p.text(2.82, yd+y, lab, SMALL)

# F. Two hypothetical clones. Color is confined to observations. The type
# status of the returned cells is unknown and no clone is labeled as a gain.
p.head(4.48, yd, 'F', 'Barcoded progenitor clones')
LSK, LK = '#33415C', '#91A9C8'
xl, xr, xend = 5.20, 5.92, 6.62
p.text((xl+xr)/2, yd+.36, 'Day 2', SMALL, 'center', bold=True)
p.text(xend, yd+.36, 'Day 6', SMALL, 'center', bold=True)
for left, right in [(4.91, 6.20), (6.32, 6.92)]:
    p.line([left,right], [yd+.47]*2, LINE, .6)
for x, label in [(xl,'Sampled'), (xr,'Returned'), (xend,'Sampled')]:
    p.text(x, yd+.58, label, SMALL, 'center')
for i, (label, early, late) in enumerate([('A', [1,0], [1,1,1,0,0]), ('B', [0,0], [1,1,0])]):
    y = yd+.83+.27*i
    p.text(4.87, y, 'Clone '+label, SMALL, 'right')
    for x, obs in [(xl, early), (xend, late)]:
        for j, value in enumerate(obs):
            p.dot(x+.112*(j-(len(obs)-1)/2), y, .045, NAVY if value else 'white', NAVY if value else MID, .65)
    p.text(xr, y, 'Unknown', SMALL, 'center', italic=True)
p.dot(4.61, yd+1.35, .044, NAVY)
p.text(4.70, yd+1.35, 'Target type', SMALL)
p.dot(5.60, yd+1.35, .044, 'white', MID, .65)
p.text(5.69, yd+1.35, 'Other types', SMALL)
p.text(4.54, yd+1.60, 'The returned cells form the founder', SMALL)
p.text(4.54, yd+1.75, 'of each day-6 family.', SMALL)

# G. Minimum share of new cells as the allowed share of positive clones grows.
yg = 6.18
p.head(.02, yg, 'G', 'Minimum day-6 gains by cell type')
C = pd.read_csv(ROOT/'barcoding/results/curves.csv')
S = pd.read_csv(ROOT/'barcoding/results/summary.csv').set_index('type')
ax = axes(fig, .52, yg+.32, 2.10, 1.02)
styles = [('neutrophil', 'Neutrophil', INK, '-'), ('monocyte', 'Monocyte', LINE, (0, (4, 1.2))), ('basophil', 'Basophil', LINE, (0, (1, 1)))]
for k, (name, lab, col, ls) in enumerate(styles):
    u = C[C.type == name]
    r = S.loc[name]
    assert int(r.R) == int(np.ceil(3*r.day2_positive/r.day2_clones*r.clones))
    assert u.loc[u.R==r.R, 'families'].item() == r.families
    ax.plot(100*u.share, 100*u.families/u.positive, color=col, lw=1.5, ls=ls, zorder=3)
    ax.plot(100*u.share, 100*u.sizes/u.positive, color='#B5BDC9', lw=1.1, zorder=2)
    # Allowance used in the text: three times the share of positive clones sampled at day 2.
    ax.scatter(100*S.R[name]/S.clones[name], 100*S.families[name]/S.positive[name], s=20, color=GAIN, edgecolors='white', linewidths=.5, zorder=5)
    ax.plot([13.2, 16.4], [92-13*k]*2, color=col, lw=1.5, ls=ls)
    ax.text(17.2, 92-13*k, lab, fontsize=SMALL, va='center')
ax.plot([13.2, 16.4], [53]*2, color='#B5BDC9', lw=1.1)
ax.text(17.2, 53, 'Clone sizes only', fontsize=SMALL, va='center')
ax.scatter(14.8, 40, s=20, color=GAIN, edgecolors='white', linewidths=.5)
ax.text(17.2, 40, 'Threefold limit', fontsize=SMALL, va='center')
ax.set(xlim=(0, 30), ylim=(0, 100), xticks=[0, 10, 20, 30], yticks=[0, 50, 100])
ax.set_xlabel('Allowed positive clones at day 2 (%)')
ax.set_ylabel('Cells of each type (%)')

# H. The same minimum within each starting population.
p.head(3.00, yg, 'H', 'Day-6 gains by starting population')
P = pd.read_csv(ROOT/'barcoding/results/populations.csv')
order = ['neutrophil', 'monocyte', 'basophil', 'mast cell', 'megakaryocyte', 'erythroid cell']
ax = axes(fig, 4.02, yg+.32, 2.62, 1.02)
for i, t in enumerate(order):
    for j, (pop, col) in enumerate([('LSK', LSK), ('LK', LK)]):
        r = P[(P.type == t) & (P.population == pop)].iloc[0]
        y = i+(-.2 if j == 0 else .2)
        ax.barh(y, r.positive/1000, height=.34, color='white', edgecolor=col, linewidth=.8, zorder=2)
        if r.families:
            ax.barh(y, r.families/1000, height=.34, color=col, edgecolor='none', zorder=3)
z = P.set_index(['type', 'population'])
assert tuple(z.loc[('neutrophil', 'LSK'), ['families', 'positive']]) == (1838, 2011) and tuple(z.loc[('monocyte', 'LSK'), ['families', 'positive']]) == (3926, 4066)
ax.set(ylim=(5.6, -.6), yticks=range(6), xlim=(0, 4.3), xticks=[0, 1, 2, 3, 4])
ax.set_yticklabels([t.capitalize() for t in order])
ax.set_xlabel('Day-6 cells (thousands)')
ax.tick_params(axis='y', length=0)
for y, col, fill, lab in [(3.55, LSK, LSK, 'LSK, minimum gains'), (4.25, LK, LK, 'LK, minimum gains'), (4.95, MID, 'white', 'All cells of the type')]:
    ax.add_patch(Rectangle((2.02, y-.17), .22, .34, fc=fill, ec=col, lw=.8, zorder=4))
    ax.text(2.34, y, lab, fontsize=SMALL, va='center')
print(save(fig, 'Figure2', sys.argv[1] if len(sys.argv) > 1 else None))
