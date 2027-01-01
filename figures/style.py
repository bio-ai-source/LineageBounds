"""Shared look and drawing helpers for the article figures.

All lettering is black. Two text sizes are used (8 pt for panel headings and axis
labels, 7 pt for ticks, keys and annotations) and bold 11-pt panel letters. Colors
carry one meaning throughout: blue, positive with a positive founder; orange, gain;
teal, protein; purple, promoter; ochre, RNA.
"""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MplPath
from matplotlib.text import Text
from matplotlib.transforms import Bbox

ROOT = Path(__file__).resolve().parent.parent
INK = '#000000'
LINE, MID, LIGHT, PALE = '#4A5565', '#8D97A5', '#CFD5DD', '#EEF1F5'
GREY = LINE
INHERIT, GAIN, NEG = '#2F6DB3', '#D95F0E', '#D3D9E0'
PROTEIN, PROMOTER, RNA, NAVY = '#00857A', '#7A5BA6', '#A9760A', '#14304F'
EARLY, WRONG = '#4A5565', '#B0235F'
TINT_GAIN, TINT_INHERIT = '#FBE9DC', '#E3EDF8'
TINT_PROTEIN, TINT_PROMOTER, TINT_RNA = '#CFEAE6', '#E4DAF0', '#F3E3BF'
WIDTH = 7.0
BASE, SMALL, TAG = 8.0, 7.0, 11

from matplotlib.font_manager import fontManager as _fm
_SANS = next((f for f in ('Liberation Sans', 'Arial', 'Helvetica', 'DejaVu Sans')
              if any(x.name == f for x in _fm.ttflist)), 'DejaVu Sans')

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'Helvetica', 'DejaVu Sans'],
    'mathtext.fontset': 'custom', 'mathtext.rm': _SANS, 'mathtext.it': f'{_SANS}:italic',
    'mathtext.bf': f'{_SANS}:bold', 'mathtext.cal': f'{_SANS}:italic',
    'font.size': BASE, 'axes.labelsize': BASE, 'axes.titlesize': BASE, 'legend.fontsize': SMALL, 'xtick.labelsize': SMALL, 'ytick.labelsize': SMALL,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .6, 'axes.edgecolor': INK, 'axes.grid': False,
    'xtick.major.size': 2.4, 'ytick.major.size': 2.4, 'xtick.major.width': .6, 'ytick.major.width': .6,
    'xtick.color': INK, 'ytick.color': INK, 'axes.labelcolor': INK, 'text.color': INK, 'legend.frameon': False,
    'legend.handlelength': 1.4, 'legend.handletextpad': .5, 'legend.borderaxespad': .2, 'legend.columnspacing': 1.2,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'axes.labelpad': 2.5, 'xtick.major.pad': 2.2, 'ytick.major.pad': 2.2,
    'axes.unicode_minus': True, 'lines.solid_capstyle': 'round', 'hatch.linewidth': .5})

# Uniform gray below the call threshold (one tenth of the scale), then orange to wine.
SIGNAL = LinearSegmentedColormap.from_list('signal', [
    (0., '#D3D9E0'), (.0999, '#D3D9E0'), (.1, '#F7BE75'), (.30, '#E66E19'), (.62, '#B7371F'), (1., '#6B153C')], N=1024)
FRACTION = LinearSegmentedColormap.from_list('fraction', [(0., '#E8ECF0'), (.125, '#FAD0A0'), (.5, '#EF8B39'), (1., '#963410')])


def tag(fig, letter, x, y):
    """Bold panel letter at a figure position in inches from the top left."""
    w, h = fig.get_size_inches()
    fig.text(x/w, 1-y/h, letter, fontsize=TAG, fontweight='bold', ha='left', va='top', color=INK)


def axes(fig, x, y, w, h, **kw):
    """Axes from inches measured from the top left corner."""
    W, H = fig.get_size_inches()
    return fig.add_axes([x/W, 1-(y+h)/H, w/W, h/H], **kw)


def canvas(fig):
    """A full-figure drawing surface in inches, origin at the top left."""
    W, H = fig.get_size_inches()
    ax = fig.add_axes([0, 0, 1, 1], zorder=-1)
    ax.set(xlim=(0, W), ylim=(H, 0))
    ax.axis('off')
    return ax


def save(fig, name, out=None):
    out = Path(out) if out else ROOT/'figures/output'
    out.mkdir(parents=True, exist_ok=True)
    # Keep letters black independently of local plotting styles. Pad the
    # original canvas to preserve the outermost panel letters and tick labels.
    for label in fig.findobj(Text):
        label.set_color(INK)
    bounds = Bbox.from_bounds(0, 0, *fig.get_size_inches()).padded(.025)
    meta = {'CreationDate': None, 'Creator': 'LineageBounds'}
    fig.savefig(out/(name+'.pdf'), bbox_inches=bounds, metadata=meta)
    fig.savefig(out/(name+'.svg'), bbox_inches=bounds, metadata={'Date': None, 'Creator': 'LineageBounds'})
    fig.savefig(out/(name+'.png'), bbox_inches=bounds, dpi=200)
    return out/(name+'.png')


class Pen:
    """Drawing calls on a canvas in inches. Every label is black."""

    def __init__(self, fig):
        self.fig, self.c = fig, canvas(fig)

    def text(self, x, y, s, size=SMALL, ha='left', va='center', bold=False, italic=False, **kw):
        return self.c.text(x, y, s, fontsize=size, ha=ha, va=va, color=INK, fontweight='bold' if bold else 'normal',
                           fontstyle='italic' if italic else 'normal', zorder=kw.pop('zorder', 12), **kw)

    def head(self, x, y, letter, title=''):
        tag(self.fig, letter, x, y)
        if title:
            self.text(x+.22, y+.085, title, BASE, bold=True)

    def line(self, xs, ys, color=LINE, lw=.7, z=2, **kw):
        return self.c.plot(xs, ys, color=color, lw=lw, zorder=z, **kw)

    def dot(self, x, y, r, fc, ec='none', lw=.5, z=5):
        self.c.add_patch(Circle((x, y), r, fc=fc, ec=ec, lw=lw, zorder=z))

    def box(self, x, y, w, h, fc, ec='none', lw=.5, z=3, **kw):
        self.c.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=lw, zorder=z, **kw))

    def round(self, x, y, w, h, fc, ec='none', lw=.6, z=3, r=.04):
        self.c.add_patch(FancyBboxPatch((x+r, y+r), w-2*r, h-2*r, boxstyle=f'round,pad={r}', fc=fc, ec=ec, lw=lw, zorder=z))

    def oval(self, x, y, w, h, fc, ec='none', lw=.6, angle=0, z=4):
        self.c.add_patch(Ellipse((x, y), w, h, angle=angle, fc=fc, ec=ec, lw=lw, zorder=z))

    def bracket(self, a, b, y, color=LINE, dy=.04, lw=.8):
        self.line([a, a, b, b], [y-dy, y, y, y-dy], color, lw)

    def helix(self, a, b, y, amp=.036, period=.30):
        """Short double helix that marks regulatory DNA."""
        t = np.linspace(a, b, 400)
        s = lambda v: amp*np.sin((v-a)*2*np.pi/period)
        for u in np.arange(a, b, period/10):
            self.line([u, u], [y+s(u), y-s(u)], '#BBC7D2', .5, z=1)
        self.line(t, y+s(t), '#6A8196', 1.2)
        self.line(t, y-s(t), '#94A9BA', 1.1)

    def factor(self, x, y, fc, ec, label, w=.50, h=.30):
        """Rounded DNA-binding protein with a black label."""
        self.c.add_patch(Ellipse((x, y), w, h, fc=fc, ec=ec, lw=.9, zorder=8))
        self.text(x, y, label, SMALL, 'center', bold=True, zorder=13)

    def key(self, x, y, items, marker='square', step=None, size=SMALL):
        """Swatches with black labels. items: (color, label[, width])."""
        for it in items:
            col, lab = it[0], it[1]
            if marker == 'square':
                self.box(x, y-.045, .09, .09, col, ec=LIGHT if col in (PALE, 'white', NEG) else 'none', lw=.4)
            elif marker == 'dot':
                self.dot(x+.045, y, .042, col, ec=LIGHT if col in (PALE, 'white') else 'none', lw=.4)
            else:
                self.line([x, x+.14], [y, y], col, 2.0, solid_capstyle='butt')
            t = self.text(x+(.20 if marker == 'line' else .14), y, lab, size)
            x += it[2] if len(it) > 2 else step


SPECIAL = {'Z2': 'P4', 'Z3': 'P4', 'P4': 'P3', 'D': 'P3', 'P3': 'P2', 'C': 'P2', 'MS': 'EMS', 'E': 'EMS',
           'EMS': 'P1', 'P2': 'P1', 'AB': 'P0', 'P1': 'P0'}
RANK = {c: i for i, c in enumerate(['AB', 'P1', 'EMS', 'P2', 'MS', 'E', 'C', 'P3', 'D', 'P4', 'Z2', 'Z3'])}
SIDE = {'a': 0, 'l': 0, 'd': 0, 'p': 1, 'r': 1, 'v': 1}


def mother(c):
    return SPECIAL.get(c, c[:-1])


class Lineage:
    """Cell lifetimes of one recorded embryo, traced from the terminal landmark to its root."""

    def __init__(self, series, first, second, value='adj'):
        d = series[series.frame <= second]
        self.first, self.second = first, second
        life = d.groupby('cell').frame.agg(['min', 'max'])
        leaves = sorted(d.cell[d.frame == second].unique())
        cells = set(leaves)
        for c in leaves:
            while c != 'P0':
                c = mother(c)
                cells.add(c)
        self.children = {}
        for c in cells:
            if c != 'P0':
                self.children.setdefault(mother(c), []).append(c)
        for v in self.children.values():
            v.sort(key=lambda c: (RANK.get(c, 0), SIDE.get(c[-1], 0)))
        self.start, self.stop = {}, {}
        for c in cells:
            self.start[c], self.stop[c] = (life.loc[c, 'min'], life.loc[c, 'max']) if c in life.index else (0, 0)
        self.x, self.leaves = {}, []

        def place(c):
            kids = self.children.get(c, [])
            if not kids:
                self.x[c] = len(self.leaves)
                self.leaves.append(c)
            else:
                for k in kids:
                    place(k)
                self.x[c] = np.mean([self.x[k] for k in kids])
        place('P0')
        self.signal = {c: v.set_index('frame')[value] for c, v in d.groupby('cell')}

    def founder(self, c):
        while self.start[c] > self.first:
            c = mother(c)
        return c

    def segments(self, c, width=5):
        """Consecutive frames of a cell with a smoothed on or off state."""
        s = self.signal.get(c)
        if s is None:
            return [(self.start[c], self.stop[c], False)]
        on = (s.rolling(width, center=True, min_periods=1).median() >= 3.2).to_numpy()
        f = s.index.to_numpy()
        out, i = [], 0
        while i < len(f):
            j = i
            while j+1 < len(f) and on[j+1] == on[i]:
                j += 1
            out.append((f[i], f[j]+1, bool(on[i])))
            i = j+1
        return out


BRANCHES = ['ABal', 'ABar', 'ABpl', 'ABpr', 'MS', 'E', 'C', 'D', 'P4']


def branch(c):
    if c.startswith('AB'):
        return c[:4]
    if c.startswith('MS'):
        return 'MS'
    return c[0] if c[0] in 'CDE' else 'P4'


def load_tree(name):
    """Lineage object, founder calls and linked endpoint origins of one released series."""
    d = pd.read_csv(ROOT/'lineage_trees/traces.csv.gz')
    d = d[d.file == name]
    m = pd.read_csv(ROOT/'atlas/inputs/reporter_landmarks.csv.gz', usecols=['file', 'side', 'cell', 'founder', 'frame', 'adjusted'])
    m = m[m.file == name]
    x, y = m[m.side == 'x'], m[m.side == 'y']
    tree = Lineage(d, x.frame.iloc[0], y.frame.iloc[0])
    calls = x.set_index('cell').adjusted.to_dict()
    ends = y.set_index('cell')
    origin = {c: ('n' if v != 1 else ('i' if calls[f] else 'g')) for c, v, f in zip(ends.index, ends.adjusted, ends.founder)}
    return tree, calls, origin


def subtree(tree, root, x0, x1, leaves=None):
    """Horizontal positions (in the caller's units) of every cell below root, leaves evenly spaced."""
    leaves = leaves or [c for c in tree.leaves if c == root or tree.founder(c) == root or c.startswith(root)]
    pos = dict(zip(leaves, np.linspace(x0, x1, len(leaves)) if len(leaves) > 1 else [(x0+x1)/2]))

    def locate(c):
        if c not in pos:
            pos[c] = float(np.mean([locate(k) for k in tree.children[c]]))
        return pos[c]
    locate(root)
    return pos


def kymograph(pen, tree, pos, fy, color, lw=2.0, cross=LINE, width=5, first=None, z=3):
    """Cell lifetimes as vertical strips colored frame by frame, with division bars.
    pos: cell -> x (inches). fy: frame -> y (inches). color: value -> RGBA."""
    seg, col = [], []
    for c, x in pos.items():
        s = tree.signal.get(c)
        if s is None:
            continue
        v = s.sort_index().rolling(width, center=True, min_periods=1).median()
        if first is not None:
            v = v[v.index >= first]
        for f, u in v.items():
            # A small overlap hides the seams between consecutive frames.
            seg.append([(x, fy(f)), (x, fy(f+1)+.004)])
            col.append(color(u))
        kids = [k for k in tree.children.get(c, []) if k in pos]
        if len(kids) == 2:
            y = fy(tree.stop[c]+1)
            pen.line([pos[kids[0]], pos[kids[1]]], [y, y], cross, .7, z=z-1)
    pen.c.add_collection(LineCollection(seg, colors=col, linewidths=lw, capstyle='butt', zorder=z))


def colorbar(pen, x, y, w, cmap, h=.07, n=80):
    for i in range(n):
        pen.box(x+i*w/n, y-h/2, w/n+.002, h, cmap(i/(n-1)), z=3)
