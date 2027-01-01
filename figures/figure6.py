"""Figure 6. Partially grouped records and label budgets."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Figure6'})

P = ROOT/'partial'
DASH, DOT = (0, (4, 1.5)), (0, (1, 1))
fig = plt.figure(figsize=(WIDTH, 5.26))
p = Pen(fig)
W, Ht = fig.get_size_inches()

# A. The partial HLH-2 record.
p.head(.02, .02, 'A', 'Partial HLH-2 record')
f = pd.read_csv(ROOT/'atlas/results/family_map.csv')
f = f[f.file == 'HLH-2_SYS1049.csv']
m = f[(f.positive > 0) & (f.negative > 0)].sort_values(['positive', 'size'], ascending=False)
rest = int(f.positive.sum()-m.positive.sum())
assert len(m) == 48 and rest == 90 and m.positive.sum() == 128
assert (m['size'] == m.positive + m.negative).all()
others = f.loc[(f.negative == 0) & (f.positive > 0), 'positive']
recorded = int((others * (others - 1) // 2).sum())
assert others.sum() == rest and recorded == 183
ax = axes(fig, .22, .57, 1.70, 1.43)
for i, (s, pos) in enumerate(m[['size', 'positive']].to_numpy()):
    x, y = i % 16, -9.4*(i//16)
    ax.plot([x, x], [y, y+s-1], lw=.65, color=LIGHT, zorder=0)
    ax.scatter([x]*s, y+np.arange(s), s=8.5, c=[PROTEIN if j < pos else NEG for j in range(s)], linewidths=0)
ax.set(xlim=(-.8, 15.8), ylim=(-19.6, 8.2))
ax.axis('off')
p.text(1.06, .36, '48 mixed families', SMALL, 'center', bold=True)
p.text(1.06, .50, 'One stack per family', SMALL, 'center')
# One unlabeled pool. The dot coordinates carry no spatial or family meaning.
k = np.arange(rest)
angle = k * np.pi * (3 - np.sqrt(5.))
radius = .397 * np.sqrt((k + .5) / rest)
for x, y in zip(radius*np.cos(angle), radius*np.sin(angle)):
    p.dot(2.515+x, 1.27+y, .021, PROTEIN)
p.text(2.515, .36, f'{rest} positives', SMALL, 'center', bold=True)
p.text(2.515, .50, 'Labels hidden', SMALL, 'center')
p.key(.35, 2.12, [(PROTEIN, 'HLH-2 positive', 1.29), (NEG, 'HLH-2 negative', 0)], 'dot')

L = pd.read_csv(P/'hlh2_limits.csv').query('9<=J<=24')
assert L.K.eq(45).all() and L.pairs.eq(recorded).all()
case = L.loc[L.J==15].iloc[0]
assert (int(case.minimum_pairs), case.spec, case.cap8) == (244, 71, 85)
xt = [9, 15, 21, 24]
limit = 'Mixed families allowed\nfrom negative founders'
# B. Pairs of related cells required by the joint limits.
p.head(3.12, .02, 'B', 'Related pairs required')
ax = axes(fig, 3.66, .38, 1.22, 1.26)
ax.plot(L.J, L.minimum_pairs, color=INK, marker='o', ms=2.8, lw=1.3)
ax.axhline(recorded, color=LINE, lw=1.0, ls=(0, (3, 2)), zorder=1)
ax.set_yscale('log')
ax.minorticks_off()
ax.set(xticks=xt, ylim=(109, 1700), xlim=(8, 25))
ax.set_yticks([150, 300, 600, 1200], ['150', '300', '600', '1,200'])
ax.annotate(f'{int(case.minimum_pairs)}', (case.J, case.minimum_pairs), xytext=(1, 6), textcoords='offset points', fontsize=SMALL)
ax.text(8.6, 145, f'Recorded {recorded}', ha='left', va='center', fontsize=SMALL)
ax.set_xlabel(limit, linespacing=1.0)
ax.set_ylabel('Minimum pairs (log scale)')

# C. Error-free label budgets.
p.head(5.08, .02, 'C', 'Error-free label budget')
ax = axes(fig, 5.58, .38, 1.36, 1.26)
for c, col, mk in [('spec', INK, 'o'), ('cap8', LINE, 's')]:
    q = L[L[c] >= 0]
    ax.plot(q.J, q[c], color=col, marker=mk, ms=2.8, lw=1.3, mfc=col if c == 'spec' else 'white')
ax.annotate(f'{int(case.spec)}', (case.J, case.spec), xytext=(2, -10), textcoords='offset points', fontsize=SMALL)
ax.annotate(f'{int(case.cap8)}', (case.J, case.cap8), xytext=(4, -2), textcoords='offset points', fontsize=SMALL)
ax.text(8.6, 96, 'Up to 8 cells per family', ha='left', va='center', fontsize=SMALL)
ax.text(24.8, 53, 'Recorded families', ha='right', va='center', fontsize=SMALL)
ax.set(xticks=xt, ylim=(40, 100), yticks=[45, 60, 75, 90], xlim=(8, 25))
ax.set_xlabel(limit, linespacing=1.0)
ax.set_ylabel('Labels')

# D. Exact power at the joint limits.
yd = 2.46
p.head(.02, yd, 'D', 'Power for the partial record')
D = pd.read_csv(P/'joint_designs.csv').query('J==15')
Q = pd.read_csv(P/'pair_design.csv').query('J==15')
ax = axes(fig, .52, yd+.36, 1.72, 1.52)
ax.plot(D.k, 100*D.joint_power, color=INK, lw=1.6, zorder=4)
ax.plot(D.k, 100*D.hypergeom, color=LINE, lw=1.2, ls=DASH, zorder=3)
assert D.K.eq(45).all() and Q.K.eq(45).all()
# Pair-test power was evaluated only at these sample sizes.
ax.plot(Q.k, 100*Q.sampled_pair, mec=LINE, mfc='white', mew=.9, marker='o', ms=3.7, ls='none', zorder=5, clip_on=False)
ax.set(xlim=(0, 90), ylim=(0, 103), xticks=[0, 30, 60, 90], yticks=[0, 25, 50, 75, 100])
ax.set_xlabel('Labeled positive cells')
ax.set_ylabel('Power (%)')

# E. Expected detections in 70 profiles.
p.head(2.42, yd, 'E', 'Detections in 70 profiles')
v = pd.read_csv(ROOT/'atlas/results/design_budgets.csv')
ax = axes(fig, 2.88, yd+.36, 1.58, 1.52)
for c, col, ls in [('combined', INK, '-'), ('exact', LINE, DASH), ('uniform_all', MID, DOT)]:
    ax.plot(v.k, v[c], color=col, lw=1.4, ls=ls)
last = v.iloc[-1]
ax.set(xlim=(0, 50), ylim=(0, 24), xticks=[0, 25, 50], yticks=[0, 5, 10, 15, 20])
for c in ['combined', 'exact', 'uniform_all']:
    ax.text(51, last[c], f'{last[c]:.1f}', fontsize=SMALL, va='center', clip_on=False)
ax.set_xlabel('Labels per profile')
ax.set_ylabel('Expected detections')

# F. Fixed budgets for two whole-embryo designs.
p.head(4.86, yd, 'F', 'Power for whole embryos')
z = pd.read_csv(ROOT/'atlas/results/design_case_curves.csv').query('view=="adjusted"')
cases = pd.read_csv(ROOT/'atlas/results/design_cases.csv').query('view=="adjusted"').set_index('gene')
ref = pd.read_csv(ROOT/'comparison/results/protein.csv').query(
    'view=="adjusted" and frame=="all"').set_index('file')
ax = axes(fig, 5.32, yd+.36, 1.62, 1.52)
for i, (g, col) in enumerate([('LAG-1', LINE), ('HLH-2', INK)]):
    q = z[z.gene == g].sort_values('k')
    k80 = int(cases.loc[g, 'combined_stable80'])
    sure = int(ref.loc[cases.loc[g,'file'], 'spec0'])
    assert k80 == int(q.loc[q.combined_power < .8, 'k'].max()) + 1
    assert (k80, sure) == [(82, 171), (150, 198)][i]
    ax.plot(q.k, 100*q.combined_power, color=col, lw=1.4)
    ax.plot([k80]*2, [0, 80], color=col, lw=.8, ls=(0, (2, 2)))
    ax.scatter([sure], [100], s=24, marker='D', color=col, zorder=4, clip_on=False)
    ax.text(k80+6, 14, str(k80), fontsize=SMALL, va='bottom')
    yk = yd+2.48+.15*i
    fig.add_artist(plt.Line2D([5.16/W], [1-yk/Ht], color=col, marker='D', ms=3.8, ls='none'))
    p.text(5.26, yk, f'{g}, {sure} labels', SMALL)
ax.text(70, 90, 'LAG-1', ha='right', va='center', fontsize=SMALL)
ax.text(157, 60, 'HLH-2', ha='left', va='center', fontsize=SMALL)
ax.axhline(80, color=MID, lw=.7, ls=DOT, zorder=0)
ax.set(xlim=(0, 225), ylim=(0, 103), xticks=[0, 100, 200], yticks=[0, 25, 50, 75, 100])
ax.set_xlabel('Labeled positive cells')
ax.set_ylabel('Power (%)')


def key(x, y, items):
    for col, ls, lab, dx in items:
        fig.add_artist(plt.Line2D([x/W, (x+.22)/W], [1-y/Ht]*2, color=col, lw=1.5, ls=ls))
        p.text(x+.27, y, lab, SMALL)
        x += dx


key(.31, yd+2.33, [(INK, '-', 'Exact joint test', 0)])
key(.31, yd+2.48, [(LINE, DASH, 'Counting bound', 0)])
p.dot(.42, yd+2.63, .026, 'white', ec=LINE, lw=.9)
p.text(.58, yd+2.63, 'Sampled pairs', SMALL)
key(2.62, yd+2.33, [(INK, '-', 'Positive cells, combined test', 0)])
key(2.62, yd+2.48, [(LINE, DASH, 'Positive cells, diversity', 0)])
key(2.62, yd+2.63, [(MID, DOT, 'All cells, diversity', 0)])
p.text(5.10, yd+2.33, 'Error-free budgets', SMALL, bold=True)
print(save(fig, 'Figure6', sys.argv[1] if len(sys.argv) > 1 else None))
