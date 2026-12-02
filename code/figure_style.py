"""Figure style: page and type sizes, line widths, colours and a page laid out in millimetres.

Figures are 180 mm wide and set in Arial. Where Arial is not installed, Liberation Sans, which has the same
letter widths, is used and the SVG files still name Arial. Colours come from ColorBrewer ramps, one ramp per
process: the DMSO process in reds and 2-cyanopyridine in blues.
"""
from pathlib import Path
import re
import warnings

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import AutoMinorLocator, FuncFormatter

# page (mm)
W1, W15, W2 = 89.0, 120.0, 180.0      # single, 1.5 and double column. 180 fits every Nature-family journal (Nature allows 183)
H_MAX = 170.0                          # leaves room for the legend on a 247 mm page

# type (pt)
F_LET = 8.0      # panel letters, bold lowercase upright
F_LAB = 7.0      # axis labels
F_HEAD = 7.0     # heads over panels, regular weight
F_TICK = 6.5     # tick labels and in-figure text
F_LEG = 6.5      # keys (legends)
F_TINY = 5.5     # the floor: two-line category labels, colour-bar ticks

# strokes (pt), 0.25-1 pt except data lines (1.3)
LW_AX = 0.6      # frame, ticks, schematic outlines
LW_DATA = 1.3    # data lines
LW_REF = 0.6     # reference lines (equilibrium, zero, 1:1)
LW_FIT = 0.8     # fitted lines
LW_EDGE = 0.5    # marker edges and bar outlines
TICK_MAJ, TICK_MIN = 2.6, 1.4
# closed frame, ticks inward on the left and bottom only; tick labels 1.6 pt plus the tick length away
BOX = True
TICK_DIR = 'in' if BOX else 'out'
PAD = 1.6 + (TICK_MAJ if BOX else 0.0)

# colours
K = '#000000'
INK = '#1A1A1A'      # outlines of units, near-black
REDS = ('#FCBBA1', '#FB6A4A', '#CB181D')       # ColorBrewer Reds, light -> dark: DMSO (baseline)
BLUES = ('#C6DBEF', '#6BAED6', '#2171B5')      # ColorBrewer Blues: 2-cyanopyridine (proposed)
PURPLES = ('#DADAEB', '#9E9AC8', '#6A51A3')    # ColorBrewer Purples: least heat of any regenerated reagent
RED, BLUE = REDS[2], BLUES[2]
RED_BG, BLUE_BG, PURPLE_BG = '#FEE0D2', '#DEEBF7', '#EFEDF5'   # lightest steps, for units and regions
TEAL = '#41B6C4'     # water (the substance)
GREEN = '#238B45'    # water as entrainer (a third process)
BLACK = '#000000'
ORANGE = '#FD8D3C'   # ethylene oxide and published designs
WINE = '#AE017E'     # accent 2
GREY = '#8C8C8C'     # secondary data, guides
LIGHT = '#D9D9D9'    # shaded regions
DARK = '#595959'     # reference lines

# One colour and one marker per entity, fixed across every figure of a paper. Map the paper's entities to roles once.
ROLE = {
    'baseline': dict(color=RED, marker='o', ms=4.2),
    'proposed': dict(color=BLUE, marker='s', ms=3.9),
    'initial': dict(color=GREEN, marker='^', ms=4.6),
    'average': dict(color=BLACK, marker='D', ms=3.0),
    'accent1': dict(color=ORANGE, marker='v', ms=4.0),
    'accent2': dict(color=WINE, marker='h', ms=3.8),
    'neutral': dict(color=GREY, marker='o', ms=3.4),
}

REF = dict(color=DARK, lw=LW_REF, ls=(0, (1, 1.2)))    # dotted: equilibrium, zero, target
ONE2ONE = dict(color=K, lw=LW_REF, ls=(0, (3, 2)))     # dashed: 1:1 line
FIT = dict(color=K, lw=LW_FIT, ls='-')                 # fitted line
ARROW = dict(arrowstyle='-|>', mutation_scale=5, lw=LW_AX, color=K, shrinkA=0, shrinkB=0)
LEG = dict(fontsize=F_LEG, frameon=False, handlelength=1.8, handletextpad=.5, labelspacing=.35, borderaxespad=.3, borderpad=.2)

TEMP_CMAP = LinearSegmentedColormap.from_list('temp', ['#F7EBDC', '#E3B47A', '#C47A2C', '#8A4A12'])


# setup
def setup(arial_dir=None):
    """Set rcParams. Registers Arial if a font folder with arial*.ttf is found; otherwise text is set in
    Liberation Sans, which has Arial's metrics, and the SVG still names Arial first (see fix_svg_fonts)."""
    import matplotlib.font_manager as fm
    dirs = [arial_dir] if arial_dir else []
    dirs += ['C:/Windows/Fonts', '/Library/Fonts', '/System/Library/Fonts/Supplemental',
             str(Path.home() / '.fonts'), '/usr/share/fonts/truetype/msttcorefonts']
    found = False
    for d in dirs:
        if d and Path(d).is_dir():
            for f in list(Path(d).glob('arial*.ttf')) + list(Path(d).glob('Arial*.ttf')):
                fm.fontManager.addfont(str(f)); found = True
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'Liberation Sans', 'DejaVu Sans'],
        'font.size': F_TICK, 'mathtext.default': 'regular', 'axes.unicode_minus': True,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none', 'svg.hashsalt': 'figures',
        'text.color': K, 'axes.labelcolor': K, 'axes.edgecolor': K, 'xtick.color': K, 'ytick.color': K,
        'axes.linewidth': LW_AX, 'axes.labelsize': F_LAB, 'axes.titlesize': F_LAB, 'axes.labelpad': 2.0,
        'xtick.labelsize': F_TICK, 'ytick.labelsize': F_TICK, 'xtick.direction': TICK_DIR, 'ytick.direction': TICK_DIR,
        'axes.spines.top': BOX, 'axes.spines.right': BOX,
        'xtick.major.size': TICK_MAJ, 'ytick.major.size': TICK_MAJ, 'xtick.minor.size': TICK_MIN, 'ytick.minor.size': TICK_MIN,
        'xtick.major.width': LW_AX, 'ytick.major.width': LW_AX, 'xtick.minor.width': LW_AX, 'ytick.minor.width': LW_AX,
        'xtick.major.pad': PAD, 'ytick.major.pad': PAD, 'xtick.minor.pad': PAD, 'ytick.minor.pad': PAD,
        'xtick.top': False, 'ytick.right': False,
        'legend.frameon': False, 'legend.fontsize': F_LEG, 'legend.handlelength': 1.8, 'legend.handletextpad': .5,
        'legend.labelspacing': .35, 'legend.borderaxespad': .3, 'legend.borderpad': .2,
        'lines.linewidth': LW_DATA, 'lines.markersize': 3.5, 'lines.markeredgewidth': LW_EDGE, 'patch.linewidth': LW_EDGE,
        'figure.facecolor': 'white', 'axes.facecolor': 'white', 'savefig.facecolor': 'white', 'savefig.dpi': 600,
        'axes.grid': False,
    })
    return 'Arial' if found else 'Liberation Sans (Arial metrics)'


# styles
def line(role, open_marker=False, **kw):
    """plot() keywords for an entity: coloured line, filled marker with a thin black edge.
    open_marker=True flags a special state (for example outside the range of the data behind a model)."""
    r = ROLE[role]
    d = dict(color=r['color'], lw=LW_DATA, marker=r['marker'], ms=r['ms'], mew=LW_EDGE, mec=K, mfc=r['color'])
    if open_marker:
        d.update(mfc='white', mec=r['color'], mew=.6)
    d.update(kw)
    return d


def marker(role, open_marker=False, **kw):
    """plot() keywords for points without a line."""
    return line(role, open_marker, ls='none', **kw)


def bar(role_or_color):
    """bar() keywords: saturated fill and a 0.5 pt black outline."""
    c = ROLE[role_or_color]['color'] if role_or_color in ROLE else role_or_color
    return dict(color=c, edgecolor=K, linewidth=LW_EDGE)


def mix(color, t):
    """mix a colour with white; t = 0 keeps the colour, t = 1 gives white"""
    c = np.array(to_rgb(color)); return tuple(c + (1 - c) * t)


def shades(color, n, lightest=.72):
    """n shades of one hue from dark to light (for a swept parameter); lightness changes monotonically"""
    return [mix(color, t) for t in np.linspace(0, lightest, n)]


def key_line(role=None, **kw):
    """legend handle for a line with marker"""
    return Line2D([], [], **(line(role, **kw) if role else kw))


def key_marker(role, open_marker=False, **kw):
    return Line2D([], [], **marker(role, open_marker, **kw))


def key_patch(color, **kw):
    """legend handle for a bar or shaded region"""
    d = dict(fc=color, ec=K, lw=LW_EDGE); d.update(kw)
    return Rectangle((0, 0), 1, 1, **d)


def legend(ax, handles=None, labels=None, **kw):
    """frameless key inside the axes (Nature asks for keys in the figure, not colour words in the caption)"""
    d = dict(LEG); d.update(kw)
    if handles is None:
        return ax.legend(**d)
    return ax.legend(handles, labels, **d)


# page and frame
class Page:
    """figure laid out in millimetres; t is measured from the top edge"""

    def __init__(self, width=W2, height=120.0):
        if width > 183.0:
            warnings.warn(f'width {width} mm exceeds 183 mm')
        if height > H_MAX:
            warnings.warn(f'height {height} mm exceeds {H_MAX} mm')
        self.W, self.H = float(width), float(height)
        self.fig = plt.figure(figsize=(self.W / 25.4, self.H / 25.4))

    def box(self, l, t, w, h):
        return [l / self.W, 1 - (t + h) / self.H, w / self.W, h / self.H]

    def axis(self, l, t, w, h):
        ax = self.fig.add_axes(self.box(l, t, w, h))
        ax.tick_params(which='both', direction=TICK_DIR, top=False, right=False)
        return ax

    def letter(self, s, l, t):
        self.fig.text(l / self.W, 1 - t / self.H, s, fontsize=F_LET, weight='bold', va='top', ha='left')

    def head(self, x, t, s, ha='center'):
        """panel head, 7 pt regular, x and t in mm (t = baseline height from the top)"""
        return self.fig.text(x / self.W, 1 - t / self.H, s, fontsize=F_HEAD, ha=ha, va='baseline')

    def text(self, l, t, s, **kw):
        kw.setdefault('fontsize', F_TICK)
        return self.fig.text(l / self.W, 1 - t / self.H, s, **kw)

    def canvas(self, l, t, w, h):
        """axes without frame for schematics, in mm with y pointing down"""
        s = self.fig.add_axes(self.box(l, t, w, h)); s.set_xlim(0, w); s.set_ylim(h, 0); s.axis('off'); return s

    def save(self, out, stem, formats=('svg', 'pdf', 'png'), dpi=600, close=True):
        finish_axes(self.fig)
        out = Path(out); out.mkdir(parents=True, exist_ok=True)
        meta = {'svg': {'Date': None, 'Creator': None}, 'pdf': {'Creator': None, 'Producer': None, 'CreationDate': None},
                'png': {'Software': None}}
        for ext in formats:
            p = out / f'{stem}.{ext}'
            self.fig.savefig(p, dpi=dpi if ext == 'png' else None, metadata=meta.get(ext))
            if ext == 'svg':
                fix_svg_fonts(p)
        if close:
            plt.close(self.fig)


def grid(ncols, nrows, width=W2, row_h=None, left=13.5, right=1.5, top=7.0, bottom=10.0, hgap=17.0, vgap=15.0):
    """Equal panels on a grid. Returns ([(l, t, w, h), ...] row by row, page height), all in mm.
    left, hgap: room for y labels; top: room for letters (add about 4 mm for a top category axis)."""
    w = (width - left - right - hgap * (ncols - 1)) / ncols
    h = row_h if row_h is not None else round(.85 * w, 1)
    boxes = [(left + c * (w + hgap), top + r * (h + vgap), w, h) for r in range(nrows) for c in range(ncols)]
    return boxes, top + nrows * h + (nrows - 1) * vgap + bottom


def letter_pos(box, dx=12.5, dy=4.0):
    """panel letter position for a panel box: dx mm left of the axes, dy mm above it"""
    l, t, w, h = box
    return l - dx, t - dy


def ylab(ax, width_mm, off_mm=10.5):
    """place the y label a fixed distance (mm) left of the axes so labels line up across panels"""
    ax.yaxis.set_label_coords(-off_mm / width_mm, .5)


def categorical(ax, axis='x'):
    """mark an axis as categorical (bars, zones): no minor ticks"""
    setattr(ax, f'_fs_cat_{axis}', True)


def finish_axes(fig):
    """closed frame with ticks inward on the left and bottom only (BOX), or open axes (left and bottom)
    with ticks outward; no minor ticks on linear axes. A side is hidden by setting ax._fs_hide_<side> = True.
    Skips schematic canvases, colour bars and very narrow axes. The tick direction moves the tick labels, so call it
    before measuring where text sits."""
    for ax in fig.axes:
        bb = ax.get_position()
        if not ax.axison or bb.width < .06 or getattr(ax, '_fs_cbar', False):
            continue
        if type(ax).__name__ == 'SecondaryAxis':
            continue
        for k, sp in ax.spines.items():
            sides = ('left', 'bottom', 'top', 'right') if BOX else ('left', 'bottom')
            sp.set_visible(k in sides and not getattr(ax, f'_fs_hide_{k}', False)); sp.set_linewidth(LW_AX)
        ax.tick_params(which='both', direction=TICK_DIR, top=False, right=False, labeltop=False, labelright=False,
                       width=LW_AX, pad=PAD)
        ax.tick_params(which='major', length=TICK_MAJ); ax.tick_params(which='minor', length=TICK_MIN)
        if ax.get_xscale() == 'linear':
            ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        if ax.get_yscale() == 'linear':
            ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def top_categories(ax, centers, labels, edges=None):
    """group names above the axes (no spine and no ticks: the axes are open)"""
    top = ax.secondary_xaxis('top')
    top.set_xticks([]); top.set_xticks(centers, minor=True); top.set_xticklabels(labels, minor=True)
    top.tick_params(which='both', length=0, labelsize=F_TICK, pad=2.0)
    top.spines['top'].set_visible(False)
    return top


# numbers
def minus(s):
    """typographic minus sign"""
    return str(s).replace('-', '\u2212')


THOUSANDS = FuncFormatter(lambda v, p: minus(f'{v:,.0f}'))            # 10,000 on linear axes
PLAIN_LOG = FuncFormatter(lambda v, p: minus(f'{v:,.10g}'))          # 0.1, 1, 10, 1,000 on log axes


# schematics
def flow_box(cv, x, y, w, h, title, sub=None):
    """box of a flow diagram (cv from Page.canvas, mm coordinates): bold title, optional plain second line"""
    cv.add_patch(Rectangle((x, y), w, h, fc='white', ec=K, lw=LW_AX))
    if sub:
        cv.text(x + w / 2, y + h / 2 - 1.4, title, fontsize=F_LAB, weight='bold', ha='center', va='center')
        cv.text(x + w / 2, y + h / 2 + 1.9, sub, fontsize=F_TICK, ha='center', va='center')
    else:
        cv.text(x + w / 2, y + h / 2, title, fontsize=F_LAB, weight='bold', ha='center', va='center')


def arrow(cv, xy0, xy1):
    cv.annotate('', xy=xy1, xytext=xy0, arrowprops=ARROW)


def vector_cbar(page, box, cmap, vmin, vmax, ticks, label, fmt='{:g}', horizontal=False):
    """colour bar drawn as vector bands (no embedded bitmap). box = (l, t, w, h) in mm."""
    a = page.fig.add_axes(page.box(*box)); a._fs_cbar = True
    v = np.linspace(vmin, vmax, 181)
    for i in range(180):
        c = cmap((v[i] - vmin) / (vmax - vmin))
        if horizontal:
            a.add_patch(Rectangle((v[i], 0), v[i + 1] - v[i], 1, fc=c, ec=c, lw=.1))
        else:
            a.add_patch(Rectangle((0, v[i]), 1, v[i + 1] - v[i], fc=c, ec=c, lw=.1))
    if horizontal:
        a.set_xlim(vmin, vmax); a.set_ylim(0, 1); a.set_yticks([])
        a.set_xticks(ticks); a.set_xticklabels([minus(fmt.format(t)) for t in ticks]); a.set_xlabel(label, fontsize=F_LEG, labelpad=1)
    else:
        a.set_ylim(vmin, vmax); a.set_xlim(0, 1); a.set_xticks([]); a.yaxis.tick_right()
        a.set_yticks(ticks); a.set_yticklabels([minus(fmt.format(t)) for t in ticks])
        a.yaxis.set_label_position('right'); a.set_ylabel(label, fontsize=F_LEG, labelpad=2)
    for sp in a.spines.values():
        sp.set_linewidth(LW_AX)
    a.tick_params(labelsize=F_TINY, length=1.5, width=LW_AX, pad=1, direction='out')
    return a


# files and checks
def fix_svg_fonts(path):
    """Matplotlib writes text that contains super- or subscripts with the resolved font only
    ('Liberation Sans' when Arial is not installed). Name Arial first everywhere so Illustrator opens it in Arial."""
    p = Path(path); s = p.read_text(encoding='utf-8')
    s = re.sub(r"font-family: '(Liberation Sans|DejaVu Sans|Arimo)'(?!,)", "font-family: 'Arial', 'Liberation Sans', sans-serif", s)
    p.write_text(s, encoding='utf-8')
