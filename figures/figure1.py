"""Figure 1. From the regulation of hlh-1 to branch-resolved gains across molecular layers.

A summarizes published regulation (Lei et al. 2009) and the RW10112
transgene (Murray et al. 2008). It is a schematic, not a binding assay.
B renders the tracked nuclei of the RW10112 embryo at its two landmarks.
C is a two-family illustration. D is the anonymous calculation for this embryo.
E shows the recorded reporter intensity in the C and D lineages of the same embryo.
F compares RNA, promoter and protein records of muscle and epidermal regulators
(modules of Yanai et al. 2008) at the C founders and their descendants.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from style import *
plt.rcParams.update({'svg.hashsalt': 'LineageBounds-Figure1'})

from hlh1_signal import EMBRYO, traces_with_calls
meta = pd.read_csv(ROOT/'epic/epic_metadata.csv').set_index('file').loc[EMBRYO]
assert (meta.strain, meta.reporter_allele) == ('RW10112', 'stIs10089')
fig = plt.figure(figsize=(WIDTH, 8.50), dpi=300)
p = Pen(fig)
emb = pd.read_csv(ROOT/'lineage_trees/hlh1_embryo.csv')
cells = pd.read_csv(ROOT/'epic/HLH1_cells.csv').query('file==@EMBRYO and level==300')
emb = emb.merge(cells[['side', 'cell', 'local9', 'cut']], on=['side', 'cell'], validate='1:1')
assert len(emb) == len(cells) == 406
assert ((emb.local9 > emb.cut) == emb.positive).all()
assert (emb.linked_gain == ((emb.positive == 1) & (emb.founder_positive == 0))).all()
start, end = emb[emb.side == 'x'], emb[emb.side == 'y']
assert (len(start), start.positive.sum(), len(end), end.positive.sum(), end.linked_gain.sum()) == (101, 16, 305, 46, 9)
assert start[start.positive == 1].cell.str.startswith('MS').all()
assert end[(end.positive == 1) & (end.linked_gain == 0)].cell.str.startswith('MS').all()
fam = end.groupby('founder').agg(size=('cell', 'size'), pos=('positive', 'sum'), start=('founder_positive', 'first'))
occupied = fam[fam.pos > 0].sort_values(['pos', 'size'], ascending=False)
n = int(start.positive.sum())
sizes = np.sort(fam['size'])[::-1]
assert sizes[:n].sum() == 64 and len(occupied) == 21
assert (occupied.pos[:n].sum(), occupied.pos[n:].sum()) == (37, 9)
assert list(occupied.pos) == [3]*5+[2]*15+[1]
CUT = float(emb['cut'].iloc[0])

# Wine marks the muscle program and slate the epidermal branches. Layer colors are kept for panel F.
PAL_F, PAL_E = '#DFE6EE', '#5B6E86'
HLH_F, HLH_E = '#F3DCE3', '#8C2D4B'
EPI = '#93A3B5'
RED = '#C2185B'

# ---------------------------------------------------------------- A
p.head(.02, .02, 'A', 'Regulation and readout of $\\it{hlh}$-$\\it{1}$')
p.text(.15,.33,'Endogenous gene in C and D muscle precursors',SMALL,bold=True)
y0 = 1.01
p.helix(.17, 2.23, y0)
for x, fc, ec, site, name, role in [(.66, PAL_F, PAL_E, 'P1', 'PAL-1', 'Activation'),
                                    (1.64, HLH_F, HLH_E, 'E1', 'HLH-1', 'Positive feedback')]:
    p.text(x,.53,role,SMALL,'center')
    p.factor(x, .735, fc, ec, name, .68, .235)
    p.line([x,x],[.85,y0-.065],ec,1.0)
    p.box(x-.154, y0-.073, .308, .146, fc, ec, .7, z=6)
    p.text(x, y0, site, SMALL, 'center', zorder=13)
p.bracket(.39, 1.91, y0+.15, LINE, .04)
p.text(1.15, y0+.26, 'enh-1 enhancer', SMALL, 'center')
p.box(2.23,y0-.09,.72,.18,HLH_F,HLH_E,.7)
p.text(2.59,y0,'hlh-1',BASE,'center',italic=True)
p.text(2.59,y0+.26,'Coding region',SMALL,'center')
p.line([.15,3.02],[1.45,1.45],LIGHT,.7)
p.text(.15,1.62,'Promoter reporter in strain RW10112',SMALL,bold=True)
p.text(3.02,1.62,'stIs10089',SMALL,'right')
p.box(.15,1.79,1.46,.29,'#E3EDF3','#89A4B9',.7)
p.box(1.61,1.79,1.41,.29,'#F8E2EA',HLH_E,.7)
p.text(.88,1.935,'3.3-kb $\\it{hlh}$-$\\it{1}$ promoter',SMALL,'center')
p.text(2.315,1.935,'HIS-24::mCherry',BASE,'center',bold=True)
p.text(.88,2.25,'Regulatory DNA',SMALL,'center')
p.text(2.315,2.25,'Fluorescent histone fusion',SMALL,'center')

# ---------------------------------------------------------------- B
p.head(3.28, .02, 'B', 'Nuclear positions in the RW10112 embryo')
# Both B and E use the same signal, threshold and linear color scale.
POSITIVE = LinearSegmentedColormap.from_list('positive', ['#FFBD62','#EB622C','#B32649','#67183F'])
def shade(v):
    if v <= CUT:
        return '#B5BFCB'
    return POSITIVE(float(np.clip((v/CUT-1)/9,0,1)))


def embryo(frame, cx, cy, width):
    s = width/566
    p.round(cx-width/2-.06, cy-.54, width+.12, 1.08, '#F0F3F6', z=1, r=.06)
    for r in frame.sort_values(['positive','z']).itertuples():
        x, y, rad = cx+(r.x-345)*s, cy+(r.y-274)*s, .56*r.size*s/2
        p.dot(x,y,rad,shade(r.local9),ec='#81343F' if r.positive else '#FAFBFC',
              lw=.36 if r.positive else .22,z=4 if r.positive else 2)


for x, frame, level in [(4.20,start,100),(6.07,end,300)]:
    p.text(x,.34,f'{level}-cell landmark',BASE,'center',bold=True)
    embryo(frame,x,1.065,1.60)
    p.text(x,1.76,f'{int(frame.positive.sum())} of {len(frame)} positive',BASE,'center',bold=True)
    p.text(x,1.92,f'Frame {frame.frame.unique().item()}',SMALL,'center')
p.dot(3.45,2.24,.045,shade(0))
p.text(3.55,2.24,'Negative',SMALL)
p.text(4.25,2.24,'Signal / threshold',SMALL)
colorbar(p,5.23,2.24,1.55,POSITIVE,h=.085)
for val in [1,4,7,10]:
    p.text(5.23+(val-1)*1.55/9,2.11,str(val),SMALL,'center')

# ---------------------------------------------------------------- C
def history(x, y, states):
    for i in range(2):
        xx = x+(.28 if i else -.28)
        root = INHERIT if i == 0 else NEG
        p.line([xx, xx], [y, y+.17], MID, .95)
        p.dot(xx, y, .058, root)
        for k in range(2):
            mid = xx+(.118 if k else -.118)
            p.line([xx, mid, mid], [y+.17, y+.17, y+.32], MID, .95)
            for j in range(2):
                v = states[i][2*k+j]
                ex = mid+(.057 if j else -.057)
                clr = (INHERIT if i == 0 else GAIN) if v else NEG
                p.line([mid, ex, ex], [y+.32, y+.32, y+.47], MID, .95)
                p.dot(ex, y+.47, .044, clr)


yc = 2.52
p.head(.02, yc, 'C', 'Same totals, different gains')
p.text(1.36, yc+.29, '1 of 2 founders positive', SMALL, 'center')
for xx, st, lab in [(.72, [[1]*4, [0]*4], '0 gains'), (2.00, [[1, 1, 0, 0], [0, 1, 0, 1]], '2 gains')]:
    history(xx, yc+.46, st)
    p.text(xx, yc+1.08, lab, BASE, 'center', bold=True)
p.text(1.36, yc+1.25, '4 of 8 descendants positive', SMALL, 'center')
p.key(.10, yc+1.43, [(INHERIT, 'Positive founder or its positive endpoint')], 'dot', 0)
p.key(.10, yc+1.58, [(GAIN, 'Gain', .62), (NEG, 'Negative', 0)], 'dot')

# ---------------------------------------------------------------- D
p.head(2.86, yc, 'D', 'Hidden founder links in the embryo in B')
p.text(3.08, yc+.29, 'The 16 largest families have room for all 46 positives', SMALL)
x0, db = 3.16, .148
for j, size in enumerate(sizes[:n]):
    for k in range(size):
        p.dot(x0+db*j, yc+.72-.080*k, .031, 'white', MID, .6)
p.text(5.65,yc+.52,'64 positions',SMALL,bold=True)
p.text(5.65,yc+.67,'0 gains required',SMALL)
p.text(3.08, yc+.89, '21 occupied families ranked by positive count', SMALL)
xp = []
for j, row in enumerate(occupied.itertuples()):
    x = x0+.165*j+(.14 if j >= n else 0)
    xp.append(x)
    for k in range(row.size):
        p.dot(x, yc+1.26-.103*k, .043, (INHERIT if j < n else GAIN) if k < row.pos else NEG)
p.bracket(xp[0]-.06, xp[15]+.06, yc+1.37, INHERIT)
p.bracket(xp[16]-.06, xp[20]+.06, yc+1.37, GAIN)
p.text((xp[0]+xp[15])/2, yc+1.47, 'At most 37 explained by 16 founders', SMALL, 'center')
p.text((xp[16]+xp[20])/2, yc+1.47, '9 remain', SMALL, 'center')
p.text(3.08, yc+1.65, 'Minimum of 9 gains (46 − 37) in 5 families (21 − 16)', BASE, bold=True)

# ---------------------------------------------------------------- E
ye = 4.34
p.head(.02, ye, 'E', 'Restored links place eight gains in C and one in D')
tr = traces_with_calls()
first, last = int(start.frame.iloc[0]), int(end.frame.iloc[0])
tree = Lineage(tr, first, last, value='local9')
T0, top, scale = 50, ye+.42, .0076
fy = lambda f: top+(f-T0)*scale

call = end.set_index('cell')
pos, x, step = {}, .98, .152
for g in ['Caa', 'Cap', 'Cpa', 'Cpp', 'Da', 'Dp']:
    leaves = [c for c in tree.leaves if c.startswith(g)]
    w = step*(len(leaves)-1)
    pos |= subtree(tree, g, x, x+w, leaves)
    muscle = g in ('Cap', 'Cpp', 'Da', 'Dp')
    p.line([x-.06, x+w+.06], [top-.08, top-.08], HLH_E if muscle else EPI, 1.6, solid_capstyle='butt')
    p.text(x+w/2, top-.18, g, SMALL, 'center')
    x += w+(.34 if g == 'Cpp' else .20)
kymograph(p, tree, {c: v for c, v in pos.items() if tree.stop[c] >= T0}, fy, shade, lw=2.5, first=T0, width=1)
bottom = fy(last+1)
founder_x = {}
for c in tree.leaves:
    p.line([pos[c], pos[c]], [bottom, bottom+.045], MID, .5)
    assert tree.founder(c) == call.founder[c]
    gain = bool(call.linked_gain[c])
    assert gain == bool(call.positive[c])
    p.dot(pos[c], bottom+.08, .036, GAIN if gain else 'white', ec=GAIN if gain else MID, lw=.6)
    founder_x.setdefault(tree.founder(c), []).append(pos[c])
for f, v in founder_x.items():
    p.text(np.mean(v), bottom+.21, f, SMALL, 'center')
left, right = .90, max(pos.values())+.08
for f, lab in [(first, f'Frame {first}'), (last, f'Frame {last}')]:
    p.line([left, right], [fy(f), fy(f)], INK, .6, z=6, ls=(0, (2, 2)))
    p.text(left-.05, fy(f), lab, SMALL, 'right')
p.text(left-.05, bottom+.21, 'Founder', SMALL, 'right')
p.text(left-.05, top, 'Frame 50', SMALL, 'right')
kx = right+.22
p.line([kx, kx+.16], [top+.00, top+.00], HLH_E, 1.6, solid_capstyle='butt')
p.text(kx+.22, top+.00, 'Muscle branch', SMALL)
p.line([kx, kx+.16], [top+.14, top+.14], EPI, 1.6, solid_capstyle='butt')
p.text(kx+.22, top+.14, 'Epidermal branch', SMALL)
p.text(kx, top+.35, 'Signal / threshold', SMALL)
colorbar(p, kx, top+.49, 1.05, POSITIVE, h=.085)
p.text(kx, top+.61, '1', SMALL)
p.text(kx+1.05, top+.61, '10', SMALL, 'right')
p.line([kx,kx+.16],[top+.77,top+.77],shade(0),2.2)
p.text(kx+.21,top+.77,'At or below cutoff',SMALL)
p.dot(kx+.04, top+.96, .036, GAIN)
p.text(kx+.14, top+.96, 'Gain', SMALL)
p.dot(kx+.04, top+1.11, .036, 'white', ec=MID, lw=.6)
p.text(kx+.14, top+1.11, 'Negative endpoint', SMALL)

# ---------------------------------------------------------------- F
yf = 6.05
p.head(.02, yf, 'F', 'Muscle and epidermal regulators at the C founders and their descendants')
d = pd.read_csv(ROOT/'molecular1/cascade_cells.csv')
rows = [('RNA', 'pal-1', None), ('protein', 'PAL-1', None),
        ('RNA', 'hlh-1', None), ('promoter', 'hlh-1', EMBRYO[:-4]), ('protein', 'HLH-1', None), ('protein', 'UNC-120', None), ('RNA', 'myo-3', None),
        ('RNA', 'elt-1', None), ('protein', 'ELT-1', None), ('protein', 'NHR-25', None), ('protein', 'LIN-26', None), ('RNA', 'dpy-7', None)]
LAYER = {'RNA': RNA, 'promoter': PROMOTER, 'protein': PROTEIN}
founders = ['Caaa', 'Caap', 'Capa', 'Capp', 'Cpaa', 'Cpap', 'Cppa', 'Cppp']
gx0, gw = 2.30, .555
cx = {f: gx0+gw*(i+.5)+.06*(i//2) for i, f in enumerate(founders)}
ty = yf+.33
pair = lambda a, b: (cx[a]+cx[b])/2
gd = {'Caa': pair('Caaa', 'Caap'), 'Cap': pair('Capa', 'Capp'), 'Cpa': pair('Cpaa', 'Cpap'), 'Cpp': pair('Cppa', 'Cppp')}
da = {'Ca': (gd['Caa']+gd['Cap'])/2, 'Cp': (gd['Cpa']+gd['Cpp'])/2}
p.line([da['Ca'], da['Cp']], [ty, ty], LINE, .7)
p.text((da['Ca']+da['Cp'])/2, ty-.08, 'C', SMALL, 'center')
for k, v in da.items():
    p.line([v, v], [ty, ty+.06], LINE, .7)
    p.line([gd[k+'a'], gd[k+'p']], [ty+.06, ty+.06], LINE, .7)
for k, v in gd.items():
    muscle = k in ('Cap', 'Cpp')
    p.line([v, v], [ty+.06, ty+.10], LINE, .7)
    p.text(v, ty+.18, k, SMALL, 'center')
    p.line([cx[k+'a']-.24, cx[k+'p']+.22], [ty+.27, ty+.27], HLH_E if muscle else EPI, 1.6, solid_capstyle='butt')
for f in founders:
    p.text(cx[f]-.02, ty+.37, f, SMALL, 'center')
ry0, rh, gap = ty+.52, .117, .05
row_y = lambda i: ry0+i*rh+gap*sum(i >= k for k in (2, 7))
for a, b, lab in [(0, 2, 'Upstream'), (2, 7, 'Muscle module'), (7, 12, 'Epidermal module')]:
    ya, yb = row_y(a)-.06, row_y(b-1)+.06
    p.box(1.04, ya, 6.96-1.04, yb-ya, '#F4F5F7', z=0)
    p.text(.10, (ya+yb)/2, lab, SMALL, bold=True)
for i, (layer, gene, source) in enumerate(rows):
    y = row_y(i)
    q = d[(d.layer == layer) & (d.gene == gene)]
    q = q[q.source == (source or q.source.iloc[0])]
    p.box(1.10, y-.04, .05, .08, LAYER[layer], z=4)
    name = {'RNA': f'$\\it{{{gene[:-2]}}}$-$\\it{{{gene[-1]}}}$ RNA', 'promoter': '$\\it{hlh}$-$\\it{1}$ promoter', 'protein': gene+' protein'}[layer]
    p.text(1.20, y, name, SMALL)
    xs, ys = q[q.side == 'x'].set_index('cell'), q[q.side == 'y']
    for f in founders:
        if f not in xs.index:
            p.line([cx[f]-.225, cx[f]-.165], [y, y], MID, .6)
            continue
        on = bool(xs.call[f])
        p.box(cx[f]-.235, y-.037, .074, .074, INK if on else 'white', INK if on else MID, .55, z=5)
        e = ys[ys.founder == f].sort_values('cell')
        for k, r in enumerate(e.itertuples()):
            col = NEG if not r.call else (GAIN if r.gain else INHERIT)
            p.dot(cx[f]-.095+k*.076, y, .030, col, z=5)
ky = row_y(11)+.16
p.key(.10, ky, [(RNA, 'RNA atlas', .70), (PROMOTER, 'Promoter reporter', 1.06), (PROTEIN, 'Protein reporter', 1.00)], 'square')
p.box(2.90, ky-.037, .074, .074, INK, INK, .55)
p.box(3.00, ky-.037, .074, .074, 'white', MID, .55)
p.text(3.12, ky, 'Founder (+ / −)', SMALL)
p.key(4.10, ky, [(GAIN, 'Gain', .42), (INHERIT, 'Positive, founder positive', 1.35), (NEG, 'Negative', 0)], 'dot')
p.line([6.50,6.57],[ky,ky],MID,.6)
p.text(6.62,ky,'No call',SMALL)
print(save(fig, 'Figure1', sys.argv[1] if len(sys.argv) > 1 else None))
