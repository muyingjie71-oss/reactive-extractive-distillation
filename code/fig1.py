"""Fig. 1: two omissions in the published designs.

a     extractive distillation with DMSO and the published RED with ethylene oxide, for ethanol/THF/water
b     the two reactions of ethylene oxide, and what the water and the ethanol of the feed become at a selectivity of 1
c-e   impurity in the three products of each published design against the selectivity of ethylene oxide
f     costs per kmol of water in the feed

Data (in data/): costs/reagent_costs.csv, costs/tac_ethanol_thf.csv, costs/water_removal_heat_ethanol_thf.csv,
    published_designs/alcohol_lost_vs_selectivity.csv, published_designs/product_purity_vs_selectivity.csv,
    selectivity/selectivity_markers.csv
Writes figures/fig1.pdf, .svg and .png.
"""
from pathlib import Path
import matplotlib
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedLocator, NullLocator
import figure_tools as tools
from figure_tools import fs, K, T, flow, unit

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 149.5
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
FILL = {'DMSO': (fs.RED_BG, fs.REDS[0]), 'EO': ('#FEE6CE', '#FDD0A2')}
EO_TINT = '#FDAE6B'
EO_FILL = tools.EO_BOX
EO_NET = tools.EO_NET                              # ethylene oxide with its glycol sold, lighter: the best case
WATER, ALCO = tools.WATER, tools.ALCO
HLW = tools.LW_FLOW * 25.4 / 72 / 2
F_S = tools.F_UNIT                                 # stream compositions and unit names in a


A_TOP, R2 = 0.0, 37.0                              # top of the canvas of a, top of the second row
R2T, HBR = R2 + 4.8, 20.5                          # top of b, its height
R3 = R2T + HBR + 3.6                               # top of the row of c-e
R3T, R2H = R3 + 4.8, 36.0                          # axes of c-e
SL, SG = 13.5, 4.0                                 # left edge of the first panel of c-e, gap
SW = (W - 1.5 - SL - 2 * SG) / 3                   # width of a panel of c-e
pg.letter('a', 0.3, 1.0)

# a: the two processes in one strip
cv = pg.canvas(0, A_TOP, W, 37.0)
CT, CB, ST = 11.0, 27.0, 1.6
YHD, YEX, YBOT, YJOB = 5.6, 8.2, 29.8, 33.2
TR = lambda k: CT + k * ST
YM, YIN = TR(5), TR(7.5)


def cols(x0):
    return x0 + 19.0, x0 + 42.0, x0 + 64.0


def col(xc, proc, zone=None, dashed=False):
    fill, tray = FILL[proc]
    unit(cv, xc, CT, CB, 5.6, fill, tray, band=(zone[0], zone[1], EO_TINT) if zone else None, step=ST, dashed=dashed)


def exit_top(x, s, color=K, bold=False):
    flow(cv, [(x, CT), (x, YEX), (x + 3.4, YEX)], color, lw=1.0 if bold else tools.LW_FLOW); T(cv, x + 4.0, YEX, s, bold=bold)


def stream_label(xb, s):
    cv.text(xb - 6.3 - 1.0, CB - 0.1, s, fontsize=F_S, ha='right', va='bottom', ma='right', color=K, linespacing=1.0)


def link(xa, xb):
    flow(cv, [(xa, CB), (xa, YBOT), (xb - 6.3, YBOT), (xb - 6.3, YIN), (xb - 2.8, YIN)])


def job(x, s):
    T(cv, x, YJOB, s, size=F_S, ha='center')


x0 = 3.0                                           # extractive distillation with DMSO
X1, X2, X3 = cols(x0)
for xc in (X1, X2, X3):
    col(xc, 'DMSO')
flow(cv, [(x0 + 1.0, YM), (X1 - 2.8, YM)]); T(cv, x0 + 1.0, YM - 1.9, 'Feed')
exit_top(X1, 'THF'); exit_top(X2, 'Ethanol'); exit_top(X3, 'Water', WATER, bold=True)
link(X1, X2); link(X2, X3)
stream_label(X2, 'Ethanol\nWater\nDMSO'); stream_label(X3, 'Water\nDMSO')
XR = x0 + 82.0
flow(cv, [(X3, CB), (X3, YBOT), (XR, YBOT), (XR, YHD), (X1 - 6.3, YHD), (X1 - 6.3, TR(1)), (X1 - 2.8, TR(1))], fs.RED)
flow(cv, [(X2 - 6.3, YHD), (X2 - 6.3, TR(1)), (X2 - 2.8, TR(1))], fs.RED)
T(cv, XR - 1.0, YM, 'DMSO', ha='right')
job(X1, 'Extractive column'); job(X2, 'Alcohol column'); job(X3, 'Recovery column')

x0 = 93.0                                          # published reactive extractive distillation with ethylene oxide
X1, X2, X3 = cols(x0)
col(X1, 'EO', zone=(TR(3.2), TR(7.8))); col(X2, 'EO'); col(X3, 'EO', dashed=True)
flow(cv, [(x0 + 1.0, YM), (X1 - 2.8, YM)]); T(cv, x0 + 1.0, YM - 1.9, 'Feed')
flow(cv, [(x0 + 1.0, YIN), (X1 - 2.8, YIN)], fs.ORANGE)
cv.text(x0 + 1.0, YIN + 1.2, 'Ethylene\noxide', fontsize=fs.F_TICK, ha='left', va='top', color=K, linespacing=1.0)
exit_top(X1, 'THF'); exit_top(X2, 'Ethanol')
link(X1, X2)
stream_label(X2, 'Ethanol\nGlycol')
cv.text(X1 + 3.9, TR(4.4), 'Reaction\nsection', fontsize=F_S, ha='left', va='center', color=K, linespacing=1.0)
XS = x0 + 58.0
flow(cv, [(X2, CB), (X2, YBOT), (XS, YBOT), (XS, YHD), (X1 - 6.3, YHD), (X1 - 6.3, TR(1)), (X1 - 2.8, TR(1))], fs.ORANGE)
T(cv, XS - 1.0, YM, 'Glycol', ha='right')
flow(cv, [(XS + HLW, YBOT), (x0 + 77.0, YBOT)], fs.ORANGE, lw=1.0); T(cv, x0 + 77.6, YBOT, 'Glycol', bold=True)
job(X1, 'Extractive column'); job(X2, 'Alcohol column'); job(X3, 'Recovery column')   # dashed: the unit it replaces

# b: ethylene oxide reacts with water and with the alcohol
bv = pg.canvas(0, 0, W, H)                         # page coordinates in mm, y down
pg.letter('b', 0.3, R2 + 1.0)
pg.fig.canvas.draw(); _r = pg.fig.canvas.get_renderer()
kmm = 25.4 / pg.fig.dpi


def tbox(t):
    """extent of a text in page mm (x0, x1, y_top, y_bottom)"""
    bb = t.get_window_extent(_r)
    (x0, y0), (x1, y1) = bv.transData.inverted().transform([(bb.x0, bb.y0), (bb.x1, bb.y1)])
    return min(x0, x1), max(x0, x1), min(y0, y1), max(y0, y1)


def eo(xc, ymid):
    """ethylene oxide as H2C-CH2 bridged by O, the ring centred at (xc, ymid); returns its right edge"""
    g = 1.45                                        # half the gap between the two C
    yb = ymid + 1.55                                # base line of the two CH2
    lft = bv.text(xc - g, yb, 'H$_2$C', fontsize=fs.F_TICK, ha='right', va='center_baseline', color=K, zorder=6)
    rgt = bv.text(xc + g, yb, 'CH$_2$', fontsize=fs.F_TICK, ha='left', va='center_baseline', color=K, zorder=6)
    pg.fig.canvas.draw()
    probe = bv.text(0, 0, 'C', fontsize=fs.F_TICK, ha='left', va='center_baseline'); cx0, cx1, cy0, cy1 = tbox(probe); probe.remove()
    wc, hc = cx1 - cx0, cy1 - cy0
    ca, cb = (xc - g - wc / 2, yb), (xc + g + wc / 2, yb)
    o = (xc, yb - (cb[0] - ca[0]) * np.sqrt(3) / 2)
    bv.text(o[0], o[1], 'O', fontsize=fs.F_TICK, ha='center', va='center_baseline', color=K, zorder=6)
    bv.plot([xc - g + 0.2, xc + g - 0.2], [yb, yb], color=K, lw=fs.LW_AX, solid_capstyle='butt', zorder=5)
    for c in (ca, cb):                              # bonds from each C to the O, stopping short of both letters
        v = np.array(o) - np.array(c); u = v / np.hypot(*v)
        s, e = np.array(c) + u * hc * 0.58, np.array(o) - u * hc * 0.58
        bv.plot([s[0], e[0]], [s[1], e[1]], color=K, lw=fs.LW_AX, solid_capstyle='butt', zorder=5)
    return tbox(rgt)[1], tbox(lft)[0], o[1] - hc / 2, yb + hc / 2


# the two reactions, left
Y_UP, Y_LO = R2T + 2.6, R2T + 14.6                 # the two arrows
Y_MID = (Y_UP + Y_LO) / 2
XEO = 7.4
x_r, x_l, y_t, y_b = eo(XEO, Y_MID - 1.2)
bv.text(XEO, y_b + 2.2, 'Ethylene\noxide', fontsize=fs.F_TICK, ha='center', va='top', color=K, linespacing=1.0)
XS, XK, XH = x_r + 1.4, x_r + 3.4, 30.0           # stem start, fork, arrow heads
for y, (above, below, prod, pname) in zip((Y_UP, Y_LO), (('+ H$_2$O', 'Water', 'HOCH$_2$CH$_2$OH', 'Glycol'),
                                                         ('+ ROH', 'Alcohol', 'ROCH$_2$CH$_2$OH', 'Glycol ether'))):
    flow(bv, [(XS, Y_MID), (XK, Y_MID), (XK, y), (XH, y)], K, lw=fs.LW_AX)
    bv.text((XK + XH) / 2, y - 0.7, above, fontsize=fs.F_TICK, ha='center', va='bottom', color=K)
    bv.text((XK + XH) / 2, y + 0.7, below, fontsize=fs.F_TICK, ha='center', va='top', color=K)
    bv.text(XH + 1.2, y, prod, fontsize=fs.F_TICK, ha='left', va='center', color=K)
    bv.text(XH + 1.2, y + 0.7 + 1.6, pname, fontsize=fs.F_TICK, ha='left', va='center', color=K)
# the selectivity, as the x axis of c-e reads it, and the band, middle
X2 = SL + SW + SG                                  # over the left edge of d
YS = Y_UP + 1.6
st = bv.text(X2, YS, 'Selectivity =', fontsize=fs.F_TICK, ha='left', va='center', color=K)
pg.fig.canvas.draw()
XF0 = tbox(st)[1] + 1.2
num = bv.text(0, 0, 'rate constant with alcohol', fontsize=fs.F_TICK); w_ = tbox(num)[1] - tbox(num)[0]; num.remove()
XF1 = XF0 + w_ + 1.0
bv.plot([XF0, XF1], [YS, YS], color=K, lw=fs.LW_AX, zorder=5)
bv.text((XF0 + XF1) / 2, YS - 0.55, 'rate constant with water', fontsize=fs.F_TICK, ha='center', va='bottom', color=K)
bv.text((XF0 + XF1) / 2, YS + 0.55, 'rate constant with alcohol', fontsize=fs.F_TICK, ha='center', va='top', color=K)
YB = Y_LO
bv.add_patch(Rectangle((X2, YB - 1.1), 3.4, 2.2, fc=tools.EO_BAND, ec='none', zorder=2))
bv.text(X2 + 4.4, YB, 'Ethylene oxide, measured', fontsize=fs.F_TICK, ha='left', va='center', color=K)
# what the two reactions do to the feed of a at selectivity 1 (top of the measured range), right
fate = [r for r in rows('published_designs/alcohol_lost_vs_selectivity.csv') if r['design'] == 'ethanol/THF design' and float(r['selectivity']) == 1.0][0]
WCONV, ALOST = float(fate['water_conversion_pct']), float(fate['alcohol_lost_pct_of_feed_alcohol'])
XB0, WB, YB0, HB = SL + 2 * (SW + SG), SW, R2T + 4.4, 8.6   # frame over the full width of e
XMAX = 106.0
WBAR = WB * 100.0 / XMAX                           # length of a 100% bar, mm
gx = pg.axis(XB0, YB0, WB, HB)
BARS = (('Water', ((WCONV, fs.ORANGE, 'Glycol'), (100.0 - WCONV, WATER, 'Water'))),          # what each part becomes
        ('Ethanol', ((100.0 - ALOST, ALCO, 'Ethanol'), (ALOST, tools.EO_BOX, 'Glycol ether'))))
KB = HB - (2.6 + 0.75 + 1.45)                      # mm between the two bar centres (one row unit)
BHB, YTOP, YBOT_ = 2.6 / KB, 0.75 / KB, 1.45 / KB  # bar height, white above and below the bars, in row units
for y, (_, segs) in enumerate(BARS):
    x0 = 0.0
    for v, c_, lab in segs:                         # share of the water, or of the ethanol, in the feed
        gx.add_patch(Rectangle((x0, y - BHB / 2), v, BHB, fc=c_, ec=K, lw=fs.LW_EDGE, zorder=4))
        gx.text(x0 + v / 2, y, lab, ha='center', va='center', fontsize=fs.F_TICK, zorder=6)
        x0 += v
gx.set_xlim(0, XMAX); gx.xaxis.set_major_locator(FixedLocator([0, 50, 100]))
gx.set_ylim(len(BARS) - 1 + BHB / 2 + YBOT_, -BHB / 2 - YTOP)
gx.yaxis.set_major_locator(FixedLocator(range(len(BARS))))
gx.set_yticklabels([b_[0] for b_ in BARS], fontsize=fs.F_TICK)
tools.no_tick_marks(gx, 'y')
gx.set_xlabel('Share of the feed at selectivity 1 (%)')
# the parts that are not products: no way out but the three products, the impurity of c-e
xi0 = XB0 + WBAR * min(WCONV, 100.0 - ALOST) / 100.0
xi1 = XB0 + WBAR
yk = YB0 - 1.3
bv.plot([xi0, xi0, xi1, xi1], [yk + 0.8, yk, yk, yk + 0.8], color=K, lw=fs.LW_AX, solid_capstyle='butt', zorder=5)
bv.text((xi0 + xi1) / 2, yk - 0.45, 'Impurity in products', fontsize=fs.F_TICK, ha='center', va='bottom', color=K)

# c-e: product impurity against the selectivity
DESIGNS = (('ethanol/THF design', 'Ethanol/THF'), ('acetonitrile/isopropanol design', 'Acetonitrile/isopropanol'),
           ('ethanol/tert-butanol design', 'Ethanol/$\\mathit{tert}$-butanol'))   # labels inside the axes, top right
ROLES = (('other', dict(color=K, marker='s', ms=2.5, mfc='white')),
         ('glycol', dict(color=fs.ORANGE, marker='^', ms=3.0, mfc=fs.ORANGE)),
         ('alcohol', dict(color=fs.GREY, marker='o', ms=2.7, mfc=fs.LIGHT)))
sweep = rows('published_designs/product_purity_vs_selectivity.csv')
eo_band = [r for r in rows('selectivity/selectivity_markers.csv') if r['marker'] == 'ethylene oxide, measured'][0]
S0, S1 = float(eo_band['selectivity_from']), float(eo_band['selectivity_to'])
XLIM = (0.22, 2.6e4)
YLIM = (0.03, 100)
LW_S = tools.LW_LINE4                              # data lines, 1.0 pt
pretty = lambda s: s.replace('tert-', r'$\mathit{tert}$-')


def dense(ax, xs, ys, n=400):
    """points along a line drawn between data on log-log axes, in pixels"""
    lx, ly = np.log10(xs), np.log10(ys)
    t = np.linspace(lx.min(), lx.max(), n)
    return ax.transData.transform(np.column_stack([10 ** t, 10 ** np.interp(t, lx, ly)]))


def gap(bb, pts):
    dx = np.maximum(np.maximum(bb.x0 - pts[:, 0], pts[:, 0] - bb.x1), 0)
    dy = np.maximum(np.maximum(bb.y0 - pts[:, 1], pts[:, 1] - bb.y1), 0)
    return np.hypot(dx, dy).min() * kmm


def place(ax, name, own, others, hlines, avoid):
    """name a line at its data: try places along it, above and below at three distances, and keep the one that sits
    close to its own line, well clear of the other lines, the dotted lines, the markers and the other labels"""
    axbb = ax.get_window_extent(_r)
    own_d = dense(ax, *own); oth = [dense(ax, *c) for c in others]
    marks = np.vstack([ax.transData.transform(np.column_stack(c)) for c in [own] + list(others)])
    hy = [ax.transData.transform((1, h))[1] for h in hlines]
    cands = []
    lx, ly = np.log10(own[0]), np.log10(own[1])
    for lxc in np.linspace(lx.min(), lx.max(), 61):
        yc = 10 ** np.interp(lxc, lx, ly)
        for side in (1, -1):
            for dmm in (0.5, 0.8, 1.2, 1.8, 2.4, 3.0):
                off = matplotlib.transforms.offset_copy(ax.transData, fig=pg.fig, x=0, y=side * dmm / 25.4 * 72, units='points')
                for ha in ('center', 'left', 'right'):
                    t = ax.text(10 ** lxc, yc, name, transform=off, fontsize=fs.F_TICK, ha=ha, va='bottom' if side > 0 else 'top', linespacing=1.0)
                    bb = t.get_window_extent(_r); t.remove()
                    m = 0.6 / kmm
                    if bb.x0 < axbb.x0 + m or bb.x1 > axbb.x1 - m or bb.y0 < axbb.y0 + m or bb.y1 > axbb.y1 - m:
                        continue
                    d_own = gap(bb, own_d)
                    d_mk = gap(bb, marks) - 0.6
                    d_oth = min([gap(bb, o) for o in oth] + [(0 if bb.y0 <= y_ <= bb.y1 else min(abs(y_ - bb.y0), abs(y_ - bb.y1))) * kmm for y_ in hy]
                                + [np.hypot(max(ob.x0 - bb.x1, bb.x0 - ob.x1, 0), max(ob.y0 - bb.y1, bb.y0 - ob.y1, 0)) * kmm for ob in avoid] + [9.9])
                    cands.append((d_own, d_mk, d_oth, 10 ** lxc, yc, side, dmm, ha))
    tiers = ([c for c in cands if 0.25 <= c[0] <= 1.6 and c[1] >= 0.25 and c[2] >= c[0] + 0.6],   # clearly its own line's
             [c for c in cands if 0.2 <= c[0] <= 1.7 and c[1] >= 0.2 and c[2] >= c[0] + 0.25],    # between two lines, nearer its own
             cands)
    tier = next(k for k, t_ in enumerate(tiers) if t_)
    ok = tier
    best = max(tiers[tier], key=lambda c: min(c[2], 2.4) + 0.5 * min(c[1], 0.8) - 0.5 * c[0] + (min(c[0], c[2]) if tier == 2 else 0))
    d_own, d_mk, d_oth, x_, y_, side, dmm, ha = best
    off = matplotlib.transforms.offset_copy(ax.transData, fig=pg.fig, x=0, y=side * dmm / 25.4 * 72, units='points')
    t = ax.text(x_, y_, name, transform=off, fontsize=fs.F_TICK, ha=ha, va='bottom' if side > 0 else 'top', zorder=8, linespacing=1.0)
    return t, (d_own, d_mk, d_oth, ok)


axes = []
for i, (name, head_) in enumerate(DESIGNS):
    box = (SL + i * (SW + SG), R3T, SW, R2H)
    ax = pg.axis(*box); axes.append(ax)
    pg.letter('cde'[i], 0.3 if i == 0 else box[0] - 1.6, R3 + 1.0)
    mix = ax.text(0.97, 0.97, head_, transform=ax.transAxes, ha='right', va='top', fontsize=fs.F_TICK, linespacing=1.0, zorder=8)
    tools.decade_axis(ax, 'x', *XLIM, tools.SEL_LABELS)  # a tick at every decade, labels at 1, 100, 10,000
    tools.decade_axis(ax, 'y', *YLIM)
    ax.axvspan(S0, S1, color=tools.EO_BAND, lw=0, zorder=0)
    mine = [r for r in sweep if r['design'] == name]
    specs = []
    for role, st in ROLES:                          # impurity allowed by the published purity of each product
        spec = 100.0 - float([r for r in mine if r['product_role'] == role][0]['purity_as_published_pct'])
        ax.axhline(spec, zorder=1, color=st['color'], lw=fs.LW_REF, ls=(0, (1, 1.2))); specs.append(spec)
    curves, prods = [], []
    for role, st in ROLES:
        pts = sorted((float(r['selectivity']), 100.0 - float(r['purity_mol_pct'])) for r in mine if r['product_role'] == role)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], lw=LW_S, mew=0.4, mec=K, zorder=3 + (role == 'alcohol'), clip_on=False, **st)
        curves.append((np.array([p[0] for p in pts]), np.array([p[1] for p in pts])))
        prods.append(pretty([r for r in mine if r['product_role'] == role][0]['product']))
    if i:
        ax.tick_params(labelleft=False)
    pg.fig.canvas.draw()
    avoid = [mix.get_window_extent(_r)]
    if i == 0:                                      # the dotted lines named once, above the highest and the lowest
        up = matplotlib.transforms.offset_copy(ax.transData, fig=pg.fig, x=0, y=0.35 / 25.4 * 72, units='points')
        for h in (max(specs), min(specs)):
            t = ax.text(S1 * 1.45, h, 'Allowed', transform=up, fontsize=fs.F_TICK, ha='left', va='bottom', zorder=8)
            avoid.append(t.get_window_extent(_r))
    # lines that run together all along (within 1 mm) get one name
    pts = [dense(ax, *c) for c in curves]
    groups = []
    for k in range(len(curves)):
        for g_ in groups:
            if np.max(np.min(np.hypot(*(pts[k][:, None, :] - pts[g_[0]][None, :, :]).transpose(2, 0, 1)), axis=1)) * kmm < 1.0:
                g_.append(k); break
        else:
            groups.append([k])
    for g_ in groups:
        nm = ',\n'.join([prods[g_[0]]] + [prods[k].lower() if not prods[k].startswith('$') else prods[k] for k in g_[1:]])
        own = curves[g_[0]]
        others = [curves[k] for k in range(len(curves)) if k not in g_]
        t, d = place(ax, nm, own, others, specs, avoid)
        avoid.append(t.get_window_extent(_r))
    at_eo = {role: sorted(float(r['purity_mol_pct']) for r in mine if r['product_role'] == role and float(r['selectivity']) <= 1.0 + 1e-9)
             for role, _ in ROLES}
axes[0].set_ylabel('Impurity in product (mol%)'); fs.ylab(axes[0], SW, off_mm=8.6)
axes[1].set_xlabel('Selectivity (water over alcohol)')

# f: what the ethylene oxide costs (feed of a), bars
HOURS, STEAM_USD_PER_GJ, WATER_KMOL_H = 8000.0, 8.0, 34.0
heat = {round(float(r['feed_water_mol_pct'])): r for r in rows('costs/water_removal_heat_ethanol_thf.csv') if r['kind'] == 'point'}
steam_rc = float(heat[34]['DMSO_recovery_column_kW']) * 3600.0 / WATER_KMOL_H / 1e6 * STEAM_USD_PER_GJ
tac = {round(float(r['feed_water_mol_pct'])): float(r['DMSO_kUSD_per_yr']) for r in rows('costs/tac_ethanol_thf.csv')}
dmso_all = tac[34] * 1e3 / (WATER_KMOL_H * HOURS)
eo = [r for r in rows('costs/reagent_costs.csv') if r['reagent'] == 'ethylene oxide']
gross = sorted(float(r['gross_USD_per_kmol_water']) for r in eo); net = sorted(float(r['net_of_product_low']) for r in eo)
R4 = R3T + R2H + 9.6
R4T, R4H = R4 + 4.8, 19.0
F_ = (36.0, R4T, SL + 2 * (SW + SG) + SW - 36.0, R4H)   # right edge on that of e
fx = pg.axis(*F_); pg.letter('f', 0.3, R4 + 1.0)
ROWS_F = (('Recovery column steam', (steam_rc,), (fs.RED,), f'{steam_rc:.1f}'),
          ('Whole DMSO process', (dmso_all,), (fs.RED,), f'{dmso_all:.1f}'),
          ('Ethylene oxide, glycol sold', tuple(net), (fs.ORANGE, tools.EO_BOX), f'{net[0]:.1f}–{net[-1]:.0f}'),
          ('Ethylene oxide', tuple(gross), (fs.ORANGE, tools.EO_BOX), f'{gross[0]:.0f}–{gross[-1]:.0f}'))
BH_ = 0.58
YF = (0.0, 1.0, 2.3, 3.3)                          # the DMSO process, then ethylene oxide, a little apart
for y, (_, vals, cols, lab) in zip(YF, ROWS_F):
    x0 = 0.0
    for v, c_ in zip(vals, cols):
        fx.add_patch(Rectangle((x0, y - BH_ / 2), v - x0, BH_, fc=c_, ec=K, lw=fs.LW_EDGE, zorder=4))
        x0 = v
    fx.text(vals[-1] + 0.8, y, lab, ha='left', va='center', fontsize=fs.F_TICK, zorder=5)
y_eo = YF[-1]                                      # the dates, named inside the bar of ethylene oxide
fx.text(gross[0] / 2, y_eo, 'Prices of November 2025', ha='center', va='center', fontsize=fs.F_TICK, zorder=6)
fx.text((gross[0] + gross[-1]) / 2, y_eo, 'April–June 2026', ha='center', va='center', fontsize=fs.F_TICK, zorder=6)
fx.set_xlim(0, 62); fx.xaxis.set_major_locator(FixedLocator([0, 20, 40, 60]))
fx.set_ylim(YF[-1] + 0.75, -0.55)
fx.yaxis.set_major_locator(FixedLocator(YF))
fx.set_yticklabels([r[0] for r in ROWS_F], fontsize=fs.F_TICK)
tools.no_tick_marks(fx, 'y')
fx.set_xlabel('Cost (US$ per kmol of water)')

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'fig1')
