"""Figure 4. Joint limits, concentration within families and the recurrence of ALR-1 gains.

Panel F combines the two reporter recordings with the canonical daughter
identities (Sulston et al. 1983; Melkman and Sengupta 2005).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Figure4'})

fig = plt.figure(figsize=(WIDTH, 7.98))
p = Pen(fig)
W, Ht = fig.get_size_inches()

# A. Fewest gains at each number of mixed families from negative founders.
p.head(.02, .02, 'A', 'HLH-2: gains and mixed families')
q = pd.read_csv(ROOT/'comparison/results/frontiers.csv').query('file=="HLH-2_SYS1049.csv" and view=="adjusted"')
s = q.set_index('mixed').minimum.sort_index()
ref = pd.read_csv(ROOT/'comparison/results/protein.csv').query(
    'file=="HLH-2_SYS1049.csv" and view=="adjusted" and frame=="all"').iloc[0]
j0, g0 = int(s.index.min()), int(s.min())
j1, g1 = int(s.idxmin()), int(s.loc[j0])
assert (j0, g0, j1, g1) == (ref.mixed, ref.G, ref.at_min_gain, ref.at_min_mixed)
assert (ref.linked_mixed, ref['T']) == (27, 66)
ax = axes(fig, .52, .36, 1.70, 1.34)
ax.scatter(s.index, s, s=6.5, color=INK, linewidths=0, zorder=3)
ax.scatter([j0, j1], [g1, g0], s=13, color=INK, edgecolors='none', zorder=4)
ax.scatter([ref.linked_mixed], [ref['T']], s=24, marker='D', color=NAVY, zorder=4)
ax.scatter([j0], [g0], s=32, marker='x', color=WRONG, linewidths=1.5, zorder=4)
ax.plot([j0, j0, j1], [g1, g0, g0], color=WRONG, lw=.8, ls=(0, (2, 2)), zorder=1)
ax.text(9.8, 103, f'{j0} mixed, {g1} gains', va='center', fontsize=SMALL)
ax.text(27, 32, f'{j1} mixed, {g0} gains', ha='left', va='center', fontsize=SMALL)
ax.text(25, 73, 'Linked record', va='bottom', ha='center', fontsize=SMALL)
ax.text(5, 30, 'Infeasible', va='center', ha='left', fontsize=SMALL)
ax.set(xlim=(4, 50), ylim=(18, 135), xticks=[8, 16, 24, 32, 40, 48], yticks=[25, 50, 75, 100, 125])
ax.set_xlabel('Mixed families of negative founders')
ax.set_ylabel('HLH-2 gains')

# B. Recorded and expected mixed families for each profile.
p.head(2.50, .02, 'B', 'Mixed families per profile')
P = pd.read_csv(ROOT/'organization/profiles.csv').query('scheme=="matched" and metric=="linked_mixed"')
E = pd.read_csv(ROOT/'organization/concentration.csv').query('information=="anonymous" and weight==2')
d = P.merge(E[['panel', 'file', 'passes', 'evidence']], on=['panel', 'file'], validate='1:1')
assert len(d) == 160 and d.passes.sum() == 15
ax = axes(fig, 3.00, .36, 1.48, 1.34)
f = lambda v: np.sqrt(v)
ax.plot([0, f(70)], [0, f(70)], color=MID, lw=.8, ls=(0, (3, 2)), zorder=1)
for name, col, mk in [('protein', PROTEIN, 'o'), ('promoter', PROMOTER, 's')]:
    u = d[d.panel == name]
    k = u.passes == 1
    ax.scatter(f(u.exact_mean[~k]), f(u.observed[~k]), s=10, marker=mk, facecolors='none', edgecolors=col, linewidths=.7, zorder=2)
    ax.scatter(f(u.exact_mean[k]), f(u.observed[k]), s=20, marker=mk, color=col, edgecolors=INK, linewidths=.6, zorder=3)
t = [0, 5, 20, 40, 70]
ax.set(xlim=(-.25, f(72)), ylim=(-.25, f(72)), xticks=f(np.array(t)), yticks=f(np.array(t)))
ax.set_xticklabels(t)
ax.set_yticklabels(t)
for y, marker, label, col in [(.95, 'o', 'Protein', PROTEIN), (.85, 's', 'Promoter', PROMOTER)]:
    ax.scatter(.07, y, marker=marker, s=17, facecolors='none', edgecolors=col, lw=1, transform=ax.transAxes)
    ax.text(.13, y, label, ha='left', va='center', transform=ax.transAxes, fontsize=SMALL)
for a, mark, color in [(.07, 'o', PROTEIN), (.135, 's', PROMOTER)]:
    ax.scatter(a, .745, marker=mark, s=17, facecolors=color, edgecolors=INK, lw=.6, transform=ax.transAxes)
ax.text(.19, .745, 'e-value ≥ 3,200', va='center', fontsize=SMALL, transform=ax.transAxes)
ax.set_xlabel('Expected under redistribution')
ax.set_ylabel('Linked record')

# C. Detection as more of the starting record is retained.
p.head(4.76, .02, 'C', 'Profiles with concentration')
C = pd.read_csv(ROOT/'organization/concentration_summary.csv').query('weight==2')
ax = axes(fig, 5.26, .36, 1.62, 1.34)
for name, col, mk in [('promoter', PROMOTER, 's'), ('protein', PROTEIN, 'o')]:
    v = C[C.panel == name].set_index('information').loc[['anonymous', 'branch', 'counts', 'linked']].passes.to_numpy()
    ax.plot(range(4), v, color=col, marker=mk, ms=4.2, lw=1.4, clip_on=False)
    for i, k in enumerate(v):
        ax.text(i, k+(1.5 if name == 'promoter' else -1.6), str(k), ha='center', va='bottom' if name == 'promoter' else 'top', fontsize=SMALL)
    ax.text(*{'promoter': (.42, 17.2), 'protein': (2.55, 5.2)}[name], name.capitalize(), fontsize=SMALL, ha='center', va='center')
ax.set(xlim=(-.3, 3.3), ylim=(0, 27), xticks=range(4), yticks=[0, 10, 20])
ax.set_xticklabels(['Total', 'By\nbranch', 'By\nblock', 'Links'], linespacing=1.0)
ax.set_ylabel('Detected profiles')
ax.set_xlabel('Founder information')

# D. Shared ALR-1 families in two strains, with alr-1 RNA at the founder position.
al = pd.read_csv(ROOT/'organization/alr1_families.csv').query(
    'call_RW10757==0 and call_SYS139==0 and size_RW10757>0 and size_SYS139>0').copy()
al['branch'] = al.branch.replace({'germline': 'P4'})
al['order'] = al.branch.map({b: i for i, b in enumerate(BRANCHES)})
al = al.sort_values(['order', 'founder']).reset_index(drop=True)
al['majority'] = (al.fraction_RW10757 > .5) & (al.fraction_SYS139 > .5)
shared = al[al.majority].founder.tolist()
assert shared == ['ABalpppa', 'ABplaaaa', 'ABplaapa', 'ABpraaaa', 'ABpraapa', 'MSapaa']
assert len(al) == 92 and ((al.fraction_RW10757 > 0) & (al.fraction_SYS139 == 0)).sum() == 0
rna = pd.read_csv(ROOT/'organization/alr1_rna.csv').set_index('founder')['detected 10%']
strains = ['RW10757', 'SYS139']
yd = 2.20
p.head(.02, yd, 'D', 'ALR-1 reporter in 92 shared families and $\\it{alr}$-$\\it{1}$ RNA at their founders')
left, right = 1.12, 6.20
delta = .061
step = (right-left-delta*(len(BRANCHES)-1))/len(al)
xx = left+step*(al.index.to_numpy()+.5)+al.order.to_numpy()*delta
top, ht = yd+.50, .165
for i, strain in enumerate(strains):
    fraction = al['fraction_'+strain].to_numpy()
    y = top+i*ht
    p.text(.10, y+ht/2, 'Protein, '+strain, SMALL)
    p.text(6.62, y+ht/2, f'{(fraction > 0).sum()} of 92', SMALL, 'center')
    for x, val in zip(xx, fraction):
        p.box(x-step*.5, y, step, ht, FRACTION(val), 'white', .3)
y = top+2*ht+.05
p.text(.10, y+ht/2, 'RNA at founder', SMALL)
for x, fo in zip(xx, al.founder):
    if fo in rna.index:
        p.box(x-step*.5, y, step, ht, RNA if rna[fo] else PALE, 'white', .3)
    else:
        p.line([x-step*.25, x+step*.25], [y+ht/2, y+ht/2], MID, .6)
p.text(6.62, y+ht/2, f'{int(rna.sum())} of {len(rna)}', SMALL, 'center')
p.text(6.62, top-.12, 'Any positive', SMALL, 'center', bold=True)
for i, ix in enumerate(al.index[al.majority]):
    x = xx[ix]
    p.box(x-step/2, top-.008, step, 3*ht+.05+.016, 'none', NAVY, .85, z=7)
    p.line([x, x], [top-.09, top-.01], NAVY, .65)
    p.text(x, top-.15, str(i+1), SMALL, 'center', bold=True)
by = y+ht+.07
for b, block in al.groupby('branch', sort=False):
    x = xx[block.index]
    p.line([x[0]-step/2, x[-1]+step/2], [by, by], LINE, .65)
    p.text(x.mean(), by+.10, b, SMALL, 'center')
# Keys of D.
p.text(1.12, by+.33, 'Positive descendants', SMALL)
p.text(2.32, by+.33, '0%', SMALL, 'right')
colorbar(p, 2.38, by+.33, .80, FRACTION, h=.085)
p.text(3.24, by+.33, '100%', SMALL)
p.key(3.92, by+.33, [(RNA, 'RNA positive', .92), (PALE, 'RNA negative', 0)], 'square')
p.line([5.86, 5.94], [by+.33, by+.33], MID, .6)
p.text(6.02, by+.33, 'No annotation', SMALL)

# E. Recorded divisions and signal in the six families.
ye = by+.56
p.head(.02, ye, 'E', 'Six families with a positive majority in both strains')
p.text(4.62, ye+.085, 'ALR-1 signal', SMALL)
p.text(5.42, ye+.085, '0', SMALL, 'right')
colorbar(p, 5.48, ye+.085, 1.06, SIGNAL, h=.085)
p.text(6.60, ye+.085, '≥32', SMALL)
x0, x1 = 1.13, 6.99
dx = (x1-x0)/len(shared)
FATE = {'ABplaapa': 'AWA, ASG lineage', 'ABpraapa': 'AWA, ASG lineage'}
for j, g in enumerate(shared):
    x = x0+(j+.5)*dx
    p.text(x, ye+.36, f'{j+1}   {g}', SMALL, 'center', bold=True)
    if g in FATE:
        p.text(x, ye+.50, FATE[g], SMALL, 'center')
    if j:
        p.line([x-dx/2, x-dx/2], [ye+.28, ye+2.62], '#DFE4E9', .55, z=0)
p.text(1.00, ye+.50, 'Frame', SMALL, 'right')
scale = .0063
shade = lambda v: SIGNAL(0 if v < 3.2 else max(.101, min(v / 32, 1.)))
mother_calls = {}
for row, strain in enumerate(strains):
    name = 'ALR-1_'+strain+'.csv'
    tree, calls, origin = load_tree(name)
    for mother_name in ['ABplaapapa', 'ABpraapapa']:
        assert tree.founder(mother_name) == mother_name[:-2]
        mother_calls[mother_name, strain] = origin[mother_name]
    top_y = ye+[.66, 1.68][row]
    bottom = top_y+(tree.second-tree.first+1)*scale
    end_y = bottom+.055
    fy = lambda f, t=top_y, a=tree.first: t+(f-a)*scale
    p.text(.10, (bottom+top_y)/2-.07, strain, SMALL, bold=True)
    p.text(.10, (bottom+top_y)/2+.07, '27 of 30', SMALL)
    p.line([1.07, 1.07], [top_y, bottom], LINE, .65)
    for tick in (tree.first, 150, tree.second):
        y = fy(tick+.5)
        p.line([1.025, 1.07], [y, y], LINE, .65)
        p.text(.965, y, str(tick), SMALL, 'right')
        p.line([1.13, x1], [y, y], '#DBE0E7', .45, z=0, ls=(0, (2, 3)))
    n_gain = n_end = 0
    for j, g in enumerate(shared):
        x = x0+(j+.5)*dx
        leaves = [c for c in tree.leaves if tree.founder(c) == g]
        assert calls[g] == 0
        pos = subtree(tree, g, x-.33, x+.33, leaves)
        kymograph(p, tree, pos, fy, shade, lw=2.1, first=tree.first)
        for c in leaves:
            assert origin[c] in ('g', 'n')
            on = origin[c] == 'g'
            p.line([pos[c], pos[c]], [bottom, end_y], MID, .65)
            p.dot(pos[c], end_y+.035, .033, GAIN if on else 'white', ec=GAIN if on else LINE, lw=.7)
        gains = sum(origin[c] == 'g' for c in leaves)
        observed = al[al.founder == g].iloc[0]
        assert gains == observed['positive_'+strain] and len(leaves) == observed['size_'+strain]
        n_gain += gains
        n_end += len(leaves)
        p.text(x, end_y+.17, f'{gains} of {len(leaves)}', SMALL, 'center')
    assert n_gain == 27 and n_end == 30
ky = ye+2.74
p.dot(1.17, ky, .033, GAIN)
p.text(1.25, ky, 'ALR-1 positive endpoint', SMALL)
p.dot(2.72, ky, .033, 'white', ec=LINE, lw=.7)
p.text(2.80, ky, 'Negative endpoint', SMALL)
p.text(6.96, ky, 'Positive / retained descendants', SMALL, 'right')

# F. Each 450-cell mother divides into two neurons in the canonical lineage.
# Record the reporter calls at the mother, separately by strain. Daughter
# fates are annotations and are not measurements at the 450-cell landmark.
yf = ky+.24
p.head(.02, yf, 'F', 'ALR-1 in the mothers of AWA and ASG neurons')
cols = [.32, .96, 1.79, 2.67, 3.53, 4.27]
for x, label in zip(cols, ['Family', 'Founder', 'Mother', 'Daughters', *strains]):
    p.text(x, yf+.41, label, SMALL, 'center', bold=True)
p.text(1.79, yf+.265, '450 cells', SMALL, 'center')
p.text(.96, yf+.265, '100 cells', SMALL, 'center')
p.text(3.90, yf+.265, 'ALR-1 at mother', SMALL, 'center')
p.line([.08, 4.64], [yf+.495]*2, LINE, .6)
for j, (idx, side) in enumerate([(3, 'L'), (5, 'R')]):
    fo = shared[idx-1]
    mo = fo + 'pa'
    assert mo == ('ABplaapapa', 'ABpraapapa')[j]
    y0 = yf+.635+j*.265
    for x, val in zip(cols[:4], [idx, fo, mo, f'AWA{side}, ASG{side}']):
        p.text(x, y0, str(val), SMALL, 'center', bold=x == cols[0])
    for x, strain in zip(cols[4:], strains):
        state = mother_calls[mo, strain]
        assert state == ('n' if j == 1 and strain == 'SYS139' else 'g')
        p.box(x-.31, y0-.10, .62, .20, TINT_GAIN if state=='g' else PALE)
        p.text(x, y0, 'Gain' if state == 'g' else 'Negative', SMALL, 'center')
    p.line([.08, 4.64], [y0+.13]*2, LIGHT, .5)

# G. Founder RNA in recurrent and other families.
p.head(4.86, yf, 'G', 'Founder $\\it{alr}$-$\\it{1}$ RNA')
z = pd.read_csv(ROOT/'organization/alr1_rna_summary.csv').query('rule=="detected 10%" and families=="majority"').iloc[0]
ax = axes(fig, 5.62, yf+.32, 1.02, .46)
vals = [(z.group_rna, z.in_group), (z.other_rna, z.founders-z.in_group)]
for i, (a, b) in enumerate(vals):
    ax.barh(i, 100*a/b, height=.56, color=RNA, linewidth=0)
    ax.text(100*a/b+4, i, f'{int(a)} of {int(b)}', va='center', fontsize=SMALL)
ax.set(xlim=(0, 100), ylim=(1.6, -.6), yticks=[0, 1], xticks=[0, 50, 100])
ax.set_yticklabels(['Six families', 'Other'])
ax.tick_params(axis='y', length=0)
ax.set_xlabel('Founders positive (%)')
assert (int(z.group_rna), int(z.in_group), int(z.other_rna), int(z.founders)) == (5, 6, 7, 87)
print(save(fig, 'Figure4', sys.argv[1] if len(sys.argv) > 1 else None))
