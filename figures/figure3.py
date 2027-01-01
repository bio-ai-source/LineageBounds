"""Figure 3. Single-gene and shared lineage assignments, recurrent gains and ephrin signaling.

The two-gene diagram in B and the membrane diagram in E are schematics. The ephrin and its
receptor follow Chin-Sang et al. (1999) and George et al. (1998).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Figure3'})

R = ROOT/'transcriptome/results'
fig = plt.figure(figsize=(WIDTH, 8.02), dpi=600)
p = Pen(fig)
W, Ht = fig.get_size_inches()

# A. States of selected genes in the founder families.
p.head(.02, .02, 'A', 'Linked RNA calls for 16 genes in 94 founder families')
d = pd.read_csv(R/'activation.csv')
genes = list(dict.fromkeys(d.gene))
ax = axes(fig, .70, .70, 5.12, 2.20)
col = {'gained': GAIN, 'inherited': INHERIT, 'lost': '#B9CDE8', 'none': PALE}
n = d['rank'].max()
gap = .55
yy = lambda i: i+(gap if i >= 12 else 0)
for i, g in enumerate(genes):
    q = d[d.gene == g].sort_values('rank')
    assert len(q) == 94 and q.founder.is_unique
    assert list(q['rank']) == list(range(1,95))
    assert q.state.isin(['gained','inherited']).equals(q.positive > 0)
    assert (q.state == 'gained').sum() == q.recorded.iloc[0]
    assert max(0, (q.positive > 0).sum()-q.state.isin(['inherited','lost']).sum()) == q.certified.iloc[0]
    for r in q.itertuples():
        ax.add_patch(Rectangle((r.rank-1+.06, yy(i)+.10), .88, .80, fc=col[r.state], ec='none'))
    ax.text(-1.2, yy(i)+.5, g, ha='right', va='center', fontsize=SMALL, style='italic')
    ax.text(n+5.2, yy(i)+.5, str(q.certified.iloc[0]), ha='center', va='center', fontsize=SMALL, fontweight='bold')
    ax.text(n+13.6, yy(i)+.5, str(q.recorded.iloc[0]), ha='center', va='center', fontsize=SMALL)
ax.text(n+5.2, -.25, 'Minimum', ha='center', va='bottom', fontsize=SMALL, fontweight='bold')
ax.text(n+13.6, -.25, 'Linked', ha='center', va='bottom', fontsize=SMALL)
ax.text(n+9.4, -1.35, 'Families with gains', ha='center', va='bottom', fontsize=SMALL)
assert len(genes) == 16 and len(d) == 16*94
q = d[d.gene == genes[0]].sort_values('rank').reset_index(drop=True)
bottom = yy(len(genes)-1)+1.35
for b in BRANCHES:
    k = np.flatnonzero(q.branch.replace('germline', 'P4') == b)
    if len(k):
        ax.plot([k[0]+.1, k[-1]+.9], [bottom]*2, color=LINE, lw=.8, solid_capstyle='butt', clip_on=False)
        ax.text(k.mean()+.5, bottom+.25, b, ha='center', va='top', fontsize=SMALL)
ax.set(xlim=(0, n), ylim=(bottom, 0))
ax.axis('off')
p.key(.14, .335, [(GAIN, 'Positive in descendants only', 1.62), (INHERIT, 'Positive in founder and descendants', 1.98),
                 ('#B9CDE8', 'Positive in founder only', 1.38), (PALE, 'No positive call', 0)], 'square')

# B. Two genes can each allow expansion and still conflict.
yb = 3.22
p.head(.02, yb, 'B', 'One founder per family across genes')


# In the illustrative families there is one descendant per family. Small
# squares are gene states; dashes mark the gene omitted in a single-gene fit.
p.text(.92, yb+.36, 'Founders', SMALL, 'center')
p.text(1.60, yb+.36, 'Families', SMALL, 'center')
p.text(2.08, yb+.36, 'Gains', SMALL, 'center')
for x in [.92,1.60]:
    for j in range(2):
        p.text(x+(j-.5)*.19, yb+.53, str(j+1), SMALL, 'center')
founder = np.array([[1,0], [0,1]])
family = np.array([[1,1], [0,0]])
for k, (label, genes_in_fit, match) in enumerate([('Gene 1',[0],[0,1]), ('Gene 2',[1],[1,0]), ('Both',[0,1],[0,1])]):
    y = yb+.72+k*.45
    p.text(.11, y+.095, label, SMALL, bold=k==2)
    gains = 0
    for i,j in enumerate(match):
        p.line([1.12, 1.40], [y+i*.19,y+j*.19], LINE, .8)
        for gidx in range(2):
            gained = family[j,gidx] > founder[i,gidx]
            gains += int(gained and gidx in genes_in_fit)
            for centre, row, status, new in [(.92,i,founder[i,gidx],False), (1.60,j,family[j,gidx],gained)]:
                xx = centre+(gidx-.5)*.19
                yy1 = y+row*.19
                if gidx not in genes_in_fit:
                    p.line([xx-.032,xx+.032], [yy1]*2, MID, .9)
                else:
                    color = GAIN if new else (INHERIT if status else 'white')
                    p.box(xx-.054, yy1-.054, .108, .108, color, color if status else LINE, .6)
    assert gains==[0,0,1][k]
    p.text(2.08, y+.095, str(gains), BASE, 'center', bold=k==2)
for x,c,lab in [(.11,INHERIT,'Positive'),(.76,GAIN,'Gain'),(1.25,'white','Negative')]:
    p.box(x,yb+1.99,.09,.09,c,c if c!='white' else LINE,.55)
    p.text(x+.14,yb+2.035,lab,SMALL)
p.text(.11, yb+2.19, 'Columns denote genes 1 and 2.', SMALL)
p.text(.11, yb+2.33, 'Dashes mark omitted genes.', SMALL)

# Disjoint gene panels of increasing size, retaining all 7,220 genes.
q = pd.read_csv(ROOT/'shared/panels.csv').groupby('panel_size').share.agg(['mean', 'min', 'max'])
ax = axes(fig, 2.86, yb+.40, 1.62, 1.46)
xx = np.log2(q.index.to_numpy())
ax.fill_between(xx, 100*q['min'].to_numpy(), 100*q['max'].to_numpy(), color=PROTEIN, alpha=.22, lw=0)
ax.plot(xx, 100*q['mean'], color=PROTEIN, marker='o', ms=3.4, lw=1.4, mec='white', mew=.45)
ax.set(xlim=(-.55, 13.35), ylim=(30, 101), xticks=[0, 3, 6, 9, xx[-1]], yticks=[40, 60, 80, 100])
ax.set_xticklabels(['1', '8', '64', '512', '7,220'])
ax.text(.3, 46, f"{100*q['mean'].iloc[0]:.1f}%", fontsize=SMALL, fontweight='bold')
ax.text(12.6, 83, f"{100*q['mean'].iloc[-1]:.1f}%", fontsize=SMALL, ha='right', fontweight='bold')
ax.set_ylabel('Linked gains certified (%)')
ax.set_xlabel('Genes per panel')
assert len(q) == 14 and (q['mean'].diff().dropna()>=0).all()

# C. Gene-level counts under the shared assignment.
p.head(4.70, yb, 'C', 'Gains per gene')
g = pd.read_csv(ROOT/'shared/genes.csv')
s = pd.read_csv(ROOT/'shared/gene_summary.csv').iloc[0]
assert tuple(g[['linked','minimum','shared']].sum()) == (114688,44961,104464)
assert len(g)==7220 and g[['linked','minimum','shared']].max().max() <= 330
f = np.sqrt
ticks = [0, 25, 100, 300]
for k, (column, lab, rho) in enumerate([('minimum', 'Separate minima', s.spearman_minimum), ('shared', 'One shared fit', s.spearman_shared)]):
    ax = axes(fig, 5.08+k*.98, yb+.66, .84, .84)
    ax.plot([0, f(330)], [0, f(330)], color=MID, lw=.7, ls=(0, (3, 2)), zorder=1)
    ax.scatter(f(g.linked), f(g[column]), s=1.6, color=RNA, alpha=.35, linewidths=0, rasterized=True, zorder=2)
    ax.set(xlim=(-.6, f(330)), ylim=(-.6, f(330)), xticks=f(np.array(ticks)), yticks=f(np.array(ticks)))
    ax.set_xticklabels(ticks)
    ax.set_yticklabels(ticks if k == 0 else [])
    ax.set_title(lab, fontsize=SMALL, pad=3)
    ax.text(.06, .93, f'$\\rho$ = {rho:.2f}', transform=ax.transAxes, fontsize=SMALL, va='top')
    if k == 0:
        ax.set_ylabel('Gains without links')
fig.text((5.08+.49+.42)/W, 1-(yb+1.82)/Ht, 'Linked gains', fontsize=BASE, ha='center', va='center')
assert round(s.spearman_minimum, 2) == .70 and round(s.spearman_shared, 2) == .96

# D. Biological processes of the two gene classes.
yd = 5.78
p.head(.02, yd, 'D', 'Biological processes')
pr = pd.read_csv(R/'processes.csv').query('rule=="detected 10%"')
left = ['nervous system development', 'neuron projection development', 'axon guidance', 'cell adhesion', 'synapse organization']
right = ['ribosome biogenesis', 'mRNA processing', 'RNA splicing', 'cell cycle', 'chromatin organization']
ax = axes(fig, 1.86, yd+.54, 1.50, 1.32)
rows = [('gained in at least 10 families', m, GAIN) for m in left]+[('no gain required', m, INHERIT) for m in right]
for i, (k, m, c) in enumerate(rows):
    r = pr[(pr['class'] == k) & (pr.name == m)].iloc[0]
    y = -i-(.7 if i >= 5 else 0)
    ax.barh(y, -np.log10(r.fdr), height=.68, color=c, linewidth=0)
    ax.text(-.5, y, m if m.startswith(('mRNA', 'RNA')) else m.capitalize(), ha='right', va='center', fontsize=SMALL)
    ax.text(-np.log10(r.fdr)+.4, y, f'{r.k:.0f}/{r.K:.0f}', va='center', fontsize=SMALL)
ax.set(xlim=(0, 22), ylim=(-10.3, .6), yticks=[], xticks=[0, 10, 20])
ax.set_xlabel('\u2212log$_{10}$ FDR')
p.key(.09, yd+.36, [(GAIN, 'Gains in ≥10 families', 1.26), (INHERIT, 'No gain required, ≥20 positives', 0)], 'square')

# E. Ephrin and Eph receptor: schematic of neuronal signaling, then the RNA record.
xe = 3.62
p.head(xe, yd, 'E', 'Ephrin VAB-2 and Eph receptor VAB-1')
LIG_F, LIG_E, REC_F, REC_E = '#F3E3BF', '#8A6A1A', '#D9E2F1', '#3F5A8A'
my = yd+1.21
for sign, x in [(-1, xe+.42), (1, xe+1.50)]:
    pt = np.linspace(my-.52, my+.52, 26)
    xs = x+sign*.55*(pt-my)**2
    p.c.fill_betweenx(pt, xs, xe+.08 if sign == -1 else xe+1.86, color='#EEF3F8', lw=0, zorder=0)
    for dx in (-1, 1):
        p.c.plot(xs+dx*.026, pt, color='#7E97AD', lw=.5, zorder=2)
        for u, v in zip(xs, pt):
            p.oval(u+dx*.026, v, .030, .028, '#7E97AD', z=3)
# Ligand on one neuron, receptor tyrosine kinase across the membrane of its neighbor.
p.line([xe+.44, xe+.66], [my, my], LIG_E, 1.2, z=4)
p.oval(xe+.76, my, .30, .24, LIG_F, LIG_E, .9, z=5)
p.line([xe+.96, xe+1.74], [my, my], REC_E, 1.4, z=4)
for u, w, h in [(xe+1.02, .26, .26), (xe+1.22, .12, .13), (xe+1.36, .12, .13), (xe+1.70, .24, .20)]:
    p.oval(u, my, w, h, REC_F, REC_E, .9, z=5)
p.text(xe+.76, my-.24, 'VAB-2', SMALL, 'center', bold=True)
p.text(xe+1.14, my+.25, 'VAB-1', SMALL, 'center', bold=True)
p.text(xe+1.80, my+.21, 'Kinase', SMALL, 'center')
p.text(xe+.24, my-.62, 'Neuron', SMALL, 'center')
p.text(xe+1.70, my-.62, 'Neuron', SMALL, 'center')
p.text(xe+.97, yd+.36, 'Reported interaction', SMALL, 'center', bold=True)
p.text(xe+.97, my+.68, 'Signaling during', SMALL, 'center')
p.text(xe+.97, my+.82, 'epidermal enclosure', SMALL, 'center')

e = pd.read_csv(R/'ephrin.csv').set_index('gene')
p.text(xe+2.64, yd+.36, 'RNA atlas', SMALL, 'center', bold=True)
ax = axes(fig, xe+2.39, yd+.53, .93, .46)
for i, gname in enumerate(['vab-2', 'vab-1']):
    r = e.loc[gname]
    covered = int(r.occupied-r.minimum_families)
    assert covered == r.founders_positive
    ax.barh(i, covered, height=.65, color=INHERIT, linewidth=0)
    ax.barh(i, r.minimum_families, left=covered, height=.65, color=GAIN, linewidth=0)
    ax.text(r.occupied+3, i, f'{int(r.minimum_families)}', va='center', fontsize=SMALL, fontweight='bold')
ax.set(xlim=(0, 110), ylim=(1.55, -.55), yticks=[0, 1], xticks=[0, 50, 100])
ax.set_yticklabels(['vab-2', 'vab-1'], style='italic')
ax.tick_params(axis='y', length=0)
ax.set_xlabel('Occupied families')
p.key(xe+2.02, yd+1.38, [(INHERIT, 'Covered', .64), (GAIN, 'With gains', 0)], 'square')

# Transcript names distinguish RNA calls from the protein schematic.
r = e.loc['vab-2']
p.text(xe+1.98, yd+1.58, 'RNA at 360 endpoints', SMALL)
ax = axes(fig, xe+1.98, yd+1.70, 1.33, .12)
parts = [(r.ligand_only, LIG_E, 'vab-2'), (r.both, '#4D4D4D', 'Both'),
         (r.receptor_only, REC_E, 'vab-1'), (r.neither, '#D9DEE5', 'Neither')]
x = 0
for v, c, lab in parts:
    ax.barh(0, v, left=x, height=1, color=c, linewidth=0)
    x += v
ax.set(xlim=(0, x), ylim=(.5, -.5))
ax.axis('off')
assert (int(x), int(r.both), round(r.expected_both, 1)) == (360,25,40.8)
for k, (v, c, lab) in enumerate(parts):
    left = xe+1.98+(k%2)*.81
    line = yd+1.94+(k//2)*.16
    p.box(left,line-.045,.09,.09,c)
    p.text(left+.125,line,lab,SMALL,italic=lab.startswith('vab'))
    dx = [.39,.35,.39,.46][k]
    p.text(left+dx,line,('only ' if lab.startswith('vab') else '')+str(int(v)),SMALL)
print(save(fig, 'Figure3', sys.argv[1] if len(sys.argv) > 1 else None))
