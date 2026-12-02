"""Drawing helpers shared by the figures: colours of the substances and processes, flowsheet pieces
(streams, columns), log axes and zoom insets. Sizes are in mm on a page whose y axis points down.
"""
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
from matplotlib.ticker import FixedLocator, NullLocator
import figure_style as fs

K = fs.K
WATER, ALCO = fs.TEAL, fs.LIGHT                    # the substances
LEAST_LINE, LEAST = fs.PURPLES[2], '#CBC9E2'       # least heat of any regenerated reagent: line and band
PUBLISHED = fs.ORANGE                              # ethylene oxide and the published designs
LW_FLOW, HL, HW = 0.75, 1.5, 0.55                  # stream width (pt), arrowhead length and half width (mm)
F_MOL_S = 100.0 * 1000 / 3600                      # feed of every design, mol/s (100 kmol/h)
JOBS = ('Extractive column', 'Alcohol column', 'Water removal')
JOB_FILE = {'Extractive column': 'First column', 'Alcohol column': 'Alcohol column', 'Water removal': 'Water removal'}
JOB_RED = dict(zip(JOBS, fs.REDS))                 # DMSO process: light to dark, water removal darkest
JOB_BLUE = dict(zip(JOBS, fs.BLUES))               # 2-cyanopyridine route

# One meaning, one drawing: a measured range on the x axis is a band with no edge, a range of cost is an outlined box,
# a lower bound is an open square with an arrow along the curve, a single value is a filled circle. No heads in figures.
EO_BAND = '#FEDDC4'                                # ethylene oxide, measured selectivity (x range)
EO_BOX = '#FECCA7'                                 # ethylene oxide, cost range (outlined)
EO_NET = '#FFEADC'                                 # ethylene oxide with its glycol sold, the best case (outlined)
IND_REAGENT, IND_REAGENT_BG = '#238B45', '#DDF2D9' # industrial reagents: line, fill (light: the box of f is large)
IND_SEP = '#4D4D4D'                                # industrial separation (deaerator)
LW_LINE4 = 1.0                                     # data lines (Nature: lines 0.25-1 pt)
F_UNIT = 6.0                                       # stream compositions and unit names in schematics


def setup():
    """Figure style plus mathtext in the same sans family (italic n- and tert-, powers of ten)"""
    name = fs.setup()
    matplotlib.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': 'sans', 'mathtext.it': 'sans:italic',
                                'mathtext.bf': 'sans:bold', 'mathtext.cal': 'sans'})
    return name


def rows(data_dir, name):
    with open(Path(data_dir) / name, newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def T(cv, x, y, s, size=fs.F_TICK, bold=False, ha='left', va='center', **kw):
    return cv.text(x, y, s, fontsize=size, fontweight='bold' if bold else 'normal', ha=ha, va=va, color=K, **kw)


def flow(cv, pts, color=K, lw=LW_FLOW, head=True, z=3):
    """orthogonal stream with a filled arrowhead; the line stops at the base of the head"""
    p = np.asarray(pts, float)
    u = p[-1] - p[-2]; u /= np.hypot(*u); n = np.array([-u[1], u[0]])
    hl, hw = HL * (1 + 0.6 * (lw - LW_FLOW)), HW * (1 + 0.6 * (lw - LW_FLOW))
    body = p.copy()
    if head:
        body[-1] = p[-1] - u * hl * 0.85
        cv.add_patch(Polygon([p[-1], p[-1] - u * hl + n * hw, p[-1] - u * hl - n * hw], closed=True, fc=color, ec='none',
                             zorder=z + 0.2))
    cv.plot(body[:, 0], body[:, 1], color=color, lw=lw, solid_joinstyle='miter', solid_capstyle='butt', zorder=z)


def unit(cv, xc, top, bot, w, fill, tray=None, band=None, step=2.0, r=1.2, dashed=False):
    """column (tray colour given) or vessel (tray=None); band = (y0, y1, colour) marks a reaction section"""
    st = dict(boxstyle=f'round,pad=0,rounding_size={r}')
    if dashed:
        cv.add_patch(FancyBboxPatch((xc - w / 2, top), w, bot - top, fc='none', ec=K, lw=fs.LW_AX, ls=(0, (2.5, 1.5)),
                                    zorder=2, **st))
        return
    cv.add_patch(FancyBboxPatch((xc - w / 2, top), w, bot - top, fc=fill, ec='none', zorder=2, **st))
    if band:
        cv.add_patch(Rectangle((xc - w / 2, band[0]), w, band[1] - band[0], fc=band[2], ec='none', zorder=2.1))
    if tray:
        for y in np.arange(top + step, bot - step / 2, step):
            if band and band[0] - 0.3 <= y <= band[1] + 0.3:
                continue
            cv.plot([xc - w / 2 + 0.7, xc + w / 2 - 0.7], [y, y], color=tray, lw=0.35, zorder=2.2)
    cv.add_patch(FancyBboxPatch((xc - w / 2, top), w, bot - top, fc='none', ec=fs.INK, lw=fs.LW_AX, zorder=2.5, **st))


def log_axis(ax, which, lo, hi, ticks, labels=True):
    axis = ax.xaxis if which == 'x' else ax.yaxis
    (ax.set_xscale if which == 'x' else ax.set_yscale)('log')
    (ax.set_xlim if which == 'x' else ax.set_ylim)(lo, hi)
    axis.set_major_locator(FixedLocator(ticks)); axis.set_minor_locator(NullLocator())
    axis.set_major_formatter(fs.PLAIN_LOG)
    if not labels:
        ax.tick_params(**{'labelbottom' if which == 'x' else 'labelleft': False})


SEL_LABELS = (1, 100, 1e4)                         # selectivity axes: labels at 1, 100 and 10,000 in every figure


def decade_axis(ax, which, lo, hi, labelled=None):
    """A log axis with a major tick at every decade inside [lo, hi] and no minor ticks.
    Labels only at the values in `labelled` (all decades if None), so one quantity gets the same labels in every figure."""
    axis = ax.xaxis if which == 'x' else ax.yaxis
    (ax.set_xscale if which == 'x' else ax.set_yscale)('log')
    (ax.set_xlim if which == 'x' else ax.set_ylim)(lo, hi)
    k0, k1 = int(np.ceil(np.log10(lo) - 1e-9)), int(np.floor(np.log10(hi) + 1e-9))
    axis.set_major_locator(FixedLocator([10.0 ** k for k in range(k0, k1 + 1)])); axis.set_minor_locator(NullLocator())
    if labelled is None:
        axis.set_major_formatter(fs.PLAIN_LOG)
    else:
        keep = [float(v) for v in labelled]
        axis.set_major_formatter(matplotlib.ticker.FuncFormatter(
            lambda v, p: fs.PLAIN_LOG(v, p) if any(abs(v / k - 1) < 1e-9 for k in keep) else ''))


def water_axis(ax, lo=0.8, hi=100, ticks=(1, 2, 5, 10, 20, 50, 100), label=True):
    log_axis(ax, 'x', lo, hi, list(ticks))
    if label:
        ax.set_xlabel('Water in feed (mol%)')


def no_tick_marks(ax, which='x'):
    axis = ax.xaxis if which == 'x' else ax.yaxis
    for tk in axis.get_major_ticks():
        tk.tick1line.set_visible(False)
    fs.categorical(ax, which)


def stacked(ax, x, parts, width, colors, z=3):
    """one stacked bar; parts and colors bottom to top; returns the total"""
    b = 0.0
    for v, c in zip(parts, colors):
        ax.bar(x, v, width, bottom=b, color=c, edgecolor=K, linewidth=fs.LW_EDGE, zorder=z); b += v
    return b


ZOOM_LINE = dict(color=fs.DARK, lw=0.5, ls=(0, (2.5, 1.5)))       # region box on the main plot and the leader lines


def zoom(pg, ax, xlim, ylim, box_mm, links=((0, 1), (1, 1)), z=6):
    """Dashed box over (xlim, ylim) of ax and a magnified copy in a new framed axes at box_mm = (l, t, w, h) in mm.
    Returns the inset axes; the caller draws the data into it (same symbols, every point) and sets its ticks.
    links: two corners of the region box, in axes fractions of the box (0/1, 0/1), each joined by a dashed leader to the
    same corner of the inset; pass () to draw no leaders when the placement makes the link obvious."""
    from matplotlib.patches import ConnectionPatch
    (x0, x1), (y0, y1) = xlim, ylim
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, zorder=z, **ZOOM_LINE))
    ins = pg.axis(*box_mm)
    ins.set_xscale(ax.get_xscale()); ins.set_yscale(ax.get_yscale())
    ins.set_xlim(x0, x1); ins.set_ylim(y0, y1)
    ins.tick_params(labelsize=fs.F_TINY + 0.5)
    for cx, cy in links:
        xa = x0 + (x1 - x0) * cx if ax.get_xscale() == 'linear' else x0 * (x1 / x0) ** cx
        ya = y0 + (y1 - y0) * cy if ax.get_yscale() == 'linear' else y0 * (y1 / y0) ** cy
        con = ConnectionPatch(xyA=(xa, ya), coordsA=ax.transData, xyB=(cx, cy), coordsB=ins.transAxes,
                              zorder=z, **ZOOM_LINE)
        pg.fig.add_artist(con)
    return ins
