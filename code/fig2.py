"""Fig. 2: two criteria for a reaction that replaces a separation.

a     a column with reflux and one reaction stage with the same preference for water
b, c  criterion 1: product lost by one reaction stage against the selectivity of the reagent, RED (b) and MTBE (c)
d     criterion 2 as a sketch: feed handled per mole removed by a separation and by a reagent
e     cost per kmol of water against the water in the feed, RED
f     cost per kmol of oxygen against the oxygen in boiler feedwater

Data (in data/): costs/water_removal_heat_ethanol_thf.csv, two_criteria/fig2_elements.csv
Writes figures/fig2.pdf, .svg and .png.
"""
from pathlib import Path
import matplotlib
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter
import figure_tools as tools
from figure_tools import fs, K, T, flow

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 108.5
pg = fs.Page(W, H)
EL = tools.rows(DATA, 'two_criteria/fig2_elements.csv')
GREEN, GREEN_BG = tools.IND_REAGENT, tools.IND_REAGENT_BG
SEP = tools.IND_SEP                                 # industrial separation (deaerator)
EO_FILL = tools.EO_BOX                              # ethylene oxide, cost range
WATER, ALCO = tools.WATER, tools.ALCO
LAW = dict(color=K, lw=fs.LW_FIT, zorder=3)        # the law is a model line, lighter than the evidence
CIRCLE = dict(ls='none', marker='o', ms=4.2, mfc='white', mec=K, mew=0.8, zorder=7)
RND = dict(boxstyle='round,pad=0,rounding_size=1.0')


def get(panel, element, kind=None):
    r = [e for e in EL if e['panel'] == panel and e['element'] == element and (kind is None or e['kind'] == kind)]
    assert r, (panel, element, kind)
    return r


def v(r, k):
    return float(r[k])


def bar(cv, x, y, parts, h=2.2):
    for L_, c_ in parts:
        cv.add_patch(Rectangle((x, y - h / 2), L_, h, fc=c_, ec=K, lw=fs.LW_EDGE, zorder=4)); x += L_
    return x


def mixc(xw):
    return tuple(xw * np.array(to_rgb(WATER)) + (1 - xw) * np.array(to_rgb(ALCO)))


def along_law(ax, s, left, color):
    """lower bound of a selectivity: arrow from the point along the law towards higher selectivity.
    The arrow ends at three times the selectivity of the point."""
    s2 = s * 3.0
    ax.annotate('', xy=(s2, 100 * (1 - left ** (1 / s2))), xytext=(s * 1.3, 100 * (1 - left ** (1 / (s * 1.3)))), zorder=6,
                arrowprops=dict(arrowstyle='-|>', mutation_scale=5, lw=fs.LW_AX, color=color, shrinkA=0, shrinkB=0))


def unit_box(cv, x, y, w, h, label, fill):
    cv.add_patch(FancyBboxPatch((x, y), w, h, fc=fill, ec=K, lw=fs.LW_AX, zorder=2, **RND))
    T(cv, x + w / 2, y + h / 2, label, ha='center')


SW = 56.0                                           # width of the schematic canvases (a, d)
XB, XC, AW = 71.6, 132.0, 42.0                      # left edges of the axes of the RED and industry panels, width
R1, R2 = 0.0, 53.0                                  # tops of the two rows (a-c criterion 1, d-f criterion 2)
TOP = 4.8                                           # from the top of a row to the top of its axes, room for the letters
HB = AW / 6 * np.log10(300 / 1e-3)                  # b, c: x 6 decades, y 1e-3 to 300 at the same mm per decade (38.3)
HF = AW / 5 * 4                                     # f: x 5 decades, y 4 decades (33.6)
B = (XB, R1 + TOP, AW, HB); C = (XC, R1 + TOP, AW, HB)
E = (XB, R2 + TOP, AW, AW); F = (XC, R2 + TOP + AW - HF, AW, HF)
for s_, l, t in (('a', 0.3, R1 + 1.0), ('b', XB - 13.5, R1 + 1.0), ('c', XC - 13.5, R1 + 1.0),
                 ('d', 0.3, R2 + 1.0), ('e', XB - 13.5, R2 + 1.0), ('f', XC - 13.5, R2 + 1.0)):
    pg.letter(s_, l, t)
ax_b, ax_c, ax_e, ax_f = (pg.axis(*bx) for bx in (B, C, E, F))

# a: the same split by a column and by one reaction stage
col, rx = get('a', 'column')[0], get('a', 'reaction stage')[0]
alpha, nst, s_rx, l_rx = v(col, 'a'), int(v(col, 'b')), v(rx, 's_lo'), v(rx, 'y_lo') / 100
cv = pg.canvas(0, R1 + 2.0, SW, 48.0)
U = 2.2
xc, w, top, bot, ym = 13.0, 5.0, 8.5, 35.0, 21.5
clip = FancyBboxPatch((xc - w / 2, top), w, bot - top, fc='none', ec='none', **RND); cv.add_patch(clip)
for k in range(nst):
    r = Rectangle((xc - w / 2, bot - (k + 1) * (bot - top) / nst), w, (bot - top) / nst, fc=mixc(1 - k / (nst - 1)), ec='white',
                  lw=0.3, zorder=2)
    r.set_clip_path(clip); cv.add_patch(r)
cv.add_patch(FancyBboxPatch((xc - w / 2, top), w, bot - top, fc='none', ec=K, lw=fs.LW_AX, zorder=2.5, **RND))
bar(cv, 0.8, ym, [(U, WATER), (U, ALCO)]); flow(cv, [(0.8 + 2 * U + 0.4, ym), (xc - w / 2, ym)]); T(cv, 0.8, ym - 2.9, 'Feed')
yt, yb, xo = top - 3.5, bot + 3.5, 19.6
flow(cv, [(xc, top), (xc, yt), (xo - 0.5, yt)]); e_ = bar(cv, xo, yt, [(U * 0.999, ALCO)]); T(cv, e_ + 0.7, yt, 'Alcohol')
flow(cv, [(xc + 4.2, yt), (xc + 4.2, top + 1.5), (xc + w / 2, top + 1.5)]); T(cv, xc + 5.0, top + 3.6, 'Reflux')
flow(cv, [(xc, bot), (xc, yb), (xo - 0.5, yb)]); e_ = bar(cv, xo, yb, [(U * 0.998, WATER)]); T(cv, e_ + 0.7, yb, 'Water')
sa, sb = 31.0, 38.0                                 # one reaction stage, as tall as the column and with no stages in it
xm = (sa + sb) / 2
cv.add_patch(FancyBboxPatch((sa, top), sb - sa, bot - top, fc=mixc(0.5), ec=K, lw=fs.LW_AX, zorder=2, **RND))
x0 = 21.5
bar(cv, x0, ym, [(U, WATER), (U, ALCO)]); T(cv, x0, ym - 2.9, 'Feed'); flow(cv, [(x0 + 2 * U + 0.3, ym), (sa, ym)])
yg = ym + 6.0
flow(cv, [(x0, yg), (sa, yg)]); T(cv, x0, yg - 2.1, 'Reagent')
xo2 = sb + 2.5                                       # products at the top and the bottom, as for the column
flow(cv, [(xm, top), (xm, yt), (xo2 - 0.5, yt)])
cv.add_patch(Rectangle((xo2, yt - 1.1), U, 2.2, fc='none', ec=K, lw=fs.LW_EDGE, ls=(0, (1.2, 0.8)), zorder=4))  # alcohol fed
cv.add_patch(Rectangle((xo2, yt - 1.1), U * (1 - l_rx), 2.2, fc=ALCO, ec='none', zorder=4))                    # alcohol left
T(cv, xo2 + U + 0.6, yt, 'Alcohol'); T(cv, xo2 + U + 0.6, yt + 2.4, f'{100 * l_rx:.1f}% lost')
flow(cv, [(xm, bot), (xm, yb), (xo2 - 0.5, yb)])
e_ = bar(cv, xo2, yb, [(U * 0.998, WATER), (U * l_rx, ALCO)]); T(cv, e_ + 0.6, yb, 'Reacted')
YU = 43.7                                           # each unit named under it: stages and preference
T(cv, xc, YU, f'{nst} stages', ha='center'); T(cv, xc, YU + 3.0, f'Relative volatility {alpha:g}', ha='center')
T(cv, xm, YU, '1 stage', ha='center'); T(cv, xm, YU + 3.0, f'Selectivity {s_rx:g}', ha='center')


# b, c: criterion 1, loss against selectivity
def crit1(ax, box, panel, xlabel, ylabel, off):
    law = get(panel, 'one stage', 'law')[0]
    left, allowed, need = v(law, 'a'), v(law, 'y_lo'), v(law, 's_lo')
    y0, y1 = 1e-3, 300.0
    tools.decade_axis(ax, 'x', 0.1, 1e5, tools.SEL_LABELS); tools.decade_axis(ax, 'y', y0, y1)  # selectivity labelled
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); fs.ylab(ax, box[2], off_mm=off)
    s = np.logspace(-1, 5, 500)
    ax.plot(s, np.minimum(100 * (1 - left ** (1 / s)), 100), **LAW)
    ax.plot([0.1, need, need], [allowed, allowed, y0], zorder=2, **fs.REF)
    ax.plot([need], [allowed], **CIRCLE)
    ax.text(need / 1.4, allowed / 5.0, f'{need:,.0f} needed', ha='right', va='center', fontsize=fs.F_TICK, zorder=8)
    return left


left = crit1(ax_b, B, 'b', 'Selectivity (water over alcohol)', 'Alcohol lost (%)', 10.6)
eo = get('b', 'ethylene oxide')[0]
s_eo = (v(eo, 's_lo'), v(eo, 's_hi'))
ax_b.axvspan(s_eo[0], s_eo[1], color=tools.EO_BAND, lw=0, zorder=0)  # measured range on the x axis: band
cn = get('b', '2-cyanopyridine')[0]
LB_CN = dict(ls='none', marker='s', ms=4.4, mfc='white', mec=fs.BLUE, mew=1.0)
ax_b.plot([v(cn, 's_lo')], [v(cn, 'y_lo')], zorder=6, **LB_CN)
along_law(ax_b, v(cn, 's_lo'), left, fs.BLUE)
fs.legend(ax_b, [Patch(fc=tools.EO_BAND, ec='none'), Line2D([], [], **LB_CN)],
          ['Ethylene oxide', '2-Cyanopyridine'], loc='upper right', borderaxespad=0.1)

left_c = crit1(ax_c, C, 'c', 'Selectivity (isobutene over linear butenes)', 'Linear butenes lost (%)', 11.4)
rs = get('c', 'sulfonic resin')[0]
LB_RS = dict(ls='none', marker='s', ms=4.4, mfc='white', mec=GREEN, mew=1.0)
ax_c.plot([v(rs, 's_lo')], [v(rs, 'y_lo')], zorder=6, **LB_RS)
along_law(ax_c, v(rs, 's_lo'), left_c, GREEN)
ax_c.text(v(rs, 's_lo') * 10 ** 0.5, v(rs, 'y_lo') * 10 ** 0.06, 'Sulfonic\nresin', ha='left', va='center',
          fontsize=fs.F_TICK, linespacing=1.0)

# d: why a reagent pays only on dilute feeds (sketch)
D = (8.0, E[1], 46.0, E[3])
dv = pg.axis(*D)
dv.set_xlim(0, D[2]); dv.set_ylim(D[3], 0)
dv.set_xlabel('Water in feed'); dv.set_ylabel('Cost per mole of water removed'); fs.ylab(dv, D[2], off_mm=2.4)
dv.tick_params(axis='y', left=False, labelleft=False)
ox, oy, ey = 0.0, D[3], 0.0
xs0, xs1, ys0 = 3.0, 37.0, ey + 3.0                 # the falling line, at 45 degrees like the costs in e and f
ys = lambda x_: ys0 + (x_ - xs0)
dv.plot([xs0, xs1], [ys(xs0), ys(xs1)], color=fs.RED, lw=tools.LW_LINE4, zorder=3)
yr = ey + 23.5                                      # the reagent line
dv.plot([xs0, 42.0], [yr, yr], color=fs.BLUE, lw=tools.LW_LINE4, zorder=3)
xcr = xs0 + (yr - ys0)
dv.plot([xcr, xcr], [yr, oy], zorder=2, clip_on=False, **fs.REF)
dv.plot([xcr], [yr], **CIRCLE)
yl = oy - 2.8
T(dv, xcr - 1.0, yl, '← Reagent cheaper', ha='right'); T(dv, xcr + 1.0, yl, 'Column cheaper →', ha='left')
lo, hi = sorted(get('d', 'feed per mole removed'), key=lambda r: v(r, 'x_lo'))
xd, xr = 7.0, 34.0
for x_ in (xd, xr):
    dv.plot([x_ - 0.9, x_ + 0.9], [ys(x_) + 0.9, ys(x_) - 0.9], color=K, lw=fs.LW_AX, zorder=5)
dv.xaxis.set_major_locator(FixedLocator([xd, xcr, xr]))
dv.set_xticklabels([f"{v(lo, 'x_lo'):g}%", 'Break-even', f"{v(hi, 'x_lo'):g}%"])
T(dv, xd + 2.0, ys(xd) - 1.4, f"Column: {v(lo, 'a'):,.0f} mol of feed", ha='left')
T(dv, xr - 2.0, ys(xr) + 0.2, f"{v(hi, 'a'):,.0f} mol", ha='right')
T(dv, xs0 + 1.0, yr - 1.9, f"Reagent: {v(lo, 'b'):g} mol", ha='left')

# e: criterion 2 for RED (3 decades by 3)
YE = (0.1, 100)
tools.decade_axis(ax_e, 'x', 0.1, 100); tools.decade_axis(ax_e, 'y', *YE)
ax_e.set_xlabel('Water in feed (mol%)'); ax_e.set_ylabel('Cost (US$ per kmol of water)'); fs.ylab(ax_e, E[2], off_mm=10.6)
colr = get('e', 'recovery column')[0]
Ac, Bc, z0, z1 = v(colr, 'a'), v(colr, 'b'), v(colr, 'x_lo'), v(colr, 'x_hi')
eo_e = get('e', 'ethylene oxide')[0]
ax_e.add_patch(Rectangle((0.1, v(eo_e, 'y_lo')), 100 - 0.1, v(eo_e, 'y_hi') - v(eo_e, 'y_lo'), fc=EO_FILL, ec=K, lw=fs.LW_EDGE, zorder=2))
ax_e.text(0.125, (v(eo_e, 'y_lo') * v(eo_e, 'y_hi')) ** 0.5, 'Ethylene oxide', ha='left', va='center', fontsize=fs.F_TICK, zorder=8)
cn_e = get('e', '2-cyanopyridine')[0]
ax_e.axhline(v(cn_e, 'y_lo'), color=fs.BLUE, lw=tools.LW_LINE4, zorder=3)
ax_e.text(88, v(cn_e, 'y_lo') * 1.45, '2-Cyanopyridine', ha='right', va='center', fontsize=fs.F_TICK, zorder=8)
z = np.logspace(np.log10(z0), np.log10(z1), 200)
ax_e.plot(z, Ac / (z / 100) + Bc, color=fs.RED, lw=fs.LW_FIT, zorder=4)
kw_rc = {float(r['feed_water_mol_pct']): float(r['DMSO_recovery_column_kW'])
         for r in tools.rows(DATA, 'costs/water_removal_heat_ethanol_thf.csv') if r['kind'] == 'point'}
n_pts = 0
for r in get('e', 'recovery column, design'):
    if r['kind'] in ('point', 'point, open'):
        zz, yy = v(r, 'x_lo'), v(r, 'y_lo')
        if zz in kw_rc:
            assert abs(kw_rc[zz] * 3600 / zz / 1e6 * 8.0 / yy - 1) < 1e-3, (zz, yy)
        ax_e.plot([zz], [yy], zorder=5, **fs.marker('baseline')); n_pts += 1
assert n_pts == 8, n_pts
ax_e.text(0.125, 20, 'Recovery column', ha='left', va='center', fontsize=fs.F_TICK, zorder=8)
be_cn = get('e', '2-cyanopyridine, break-even')[0]
ax_e.plot([v(be_cn, 'x_lo')] * 2, [YE[0], v(be_cn, 'y_lo')], zorder=2, **fs.REF)
ax_e.plot([v(be_cn, 'x_lo')], [v(be_cn, 'y_lo')], **CIRCLE)
ax_e.text(v(be_cn, 'x_lo') / 1.2, v(be_cn, 'y_lo') / 2.2, f"{v(be_cn, 'x_lo'):.1f} mol%", ha='right', va='center', fontsize=fs.F_TICK)
pf = get('e', 'published feeds')[0]
yb0, yb1 = 0.126, 0.152
ax_e.add_patch(Rectangle((v(pf, 'x_lo'), yb0), v(pf, 'x_hi') - v(pf, 'x_lo'), yb1 - yb0, fc=fs.ORANGE, ec=K, lw=fs.LW_EDGE, zorder=5))
ax_e.text(v(pf, 'x_hi'), 0.215, 'Published feeds', ha='right', va='center', fontsize=fs.F_TICK)

# f, top: how boilers remove oxygen (keys the plot by colour)
p_top = R2 + 4.3
pv = pg.canvas(XC - 6.0, p_top, AW + 6.0, F[1] - p_top)
yp, bh = 5.3, 3.4                                   # the feedwater line and the height of the units
T(pv, 0.4, yp, 'Feedwater')
flow(pv, [(11.8, yp), (14.2, yp)])
unit_box(pv, 14.2, yp - bh / 2, 12.4, bh, 'Deaerator', fs.LIGHT)
flow(pv, [(20.4, yp - bh / 2), (20.4, 0.6)], color=SEP); T(pv, 19.2, 1.5, 'Steam vented', ha='right')
flow(pv, [(26.6, yp), (29.0, yp)])
unit_box(pv, 29.0, yp - bh / 2, 8.2, bh, 'Sulfite', GREEN_BG)
flow(pv, [(37.2, yp), (39.6, yp)])
unit_box(pv, 39.6, yp - bh / 2, AW + 6.0 - 39.6, bh, 'Boiler', 'white')

# f, plot: criterion 2 for boiler feedwater (5 decades by 4)
YF = (1, 1e4)
tools.decade_axis(ax_f, 'x', 1e-3, 100); tools.decade_axis(ax_f, 'y', *YF)
ax_f.set_xlabel('Oxygen in feedwater (ppm by mass)'); ax_f.set_ylabel('Cost (US$ per kmol of oxygen)'); fs.ylab(ax_f, F[2], off_mm=11.4)
su = get('f', 'sodium sulfite')[0]
ax_f.add_patch(Rectangle((1e-3, v(su, 'y_lo')), 100 - 1e-3, v(su, 'y_hi') - v(su, 'y_lo'), fc=GREEN_BG, ec=K, lw=fs.LW_EDGE, zorder=2))
ax_f.text(80, 2300, 'Sodium sulfite', ha='right', va='center', fontsize=fs.F_TICK, zorder=8)
de = get('f', 'deaerator')[0]
x = np.logspace(-3, 2, 300)
for k in ('a', 'b'):
    ax_f.plot(x, v(de, k) / x, color=SEP, lw=fs.LW_FIT, zorder=3)
XKG = 28.0
ax_f.text(XKG, v(de, 'b') / XKG * 1.35, '2 kg/t', rotation=-45, rotation_mode='anchor', ha='center', va='bottom', fontsize=fs.F_TICK)
ax_f.text(XKG, v(de, 'a') / XKG / 1.35, '0.5 kg/t', rotation=-45, rotation_mode='anchor', ha='center', va='top', fontsize=fs.F_TICK)
be = get('f', 'sodium sulfite, break-even')[0]
yk = 12.0                                           # height of the bracket that marks the break-even range
for xx, yy in ((v(be, 'x_lo'), v(be, 'y_hi')), (v(be, 'x_hi'), v(be, 'y_lo'))):
    ax_f.plot([xx] * 2, [yk, yy], zorder=2, **fs.REF)
    ax_f.plot([xx], [yy], **CIRCLE)
    ax_f.plot([xx] * 2, [yk / 1.15, yk * 1.15], color=K, lw=fs.LW_AX, zorder=4)
ax_f.plot([v(be, 'x_lo'), v(be, 'x_hi')], [yk, yk], color=K, lw=fs.LW_AX, zorder=4)
ax_f.text((v(be, 'x_lo') * v(be, 'x_hi')) ** 0.5, yk * 1.9, f"{v(be, 'x_lo'):.2f}–{v(be, 'x_hi'):.1f} ppm", ha='center',
          va='center', fontsize=fs.F_TICK)
ad, ft = get('f', 'after deaerator')[0], get('f', 'feed tank')[0]
yu = 1.5
ax_f.annotate('', xy=(1.25e-3, yu), xytext=(v(ad, 'x_hi'), yu), zorder=6,
              arrowprops=dict(arrowstyle='-|>', mutation_scale=5, lw=tools.LW_LINE4, color=GREEN, shrinkA=0, shrinkB=0))
ax_f.plot([v(ad, 'x_hi')] * 2, [yu / 1.2, yu * 1.2], color=GREEN, lw=tools.LW_LINE4, zorder=6)
ax_f.plot([v(ft, 'x_lo')], [yu], ls='none', marker='D', ms=3.6, mfc=GREEN, mec=K, mew=fs.LW_EDGE, zorder=6)
ax_f.text(1.3e-3, yu * 2.3, 'After deaerator', ha='left', va='center', fontsize=fs.F_TICK)
ax_f.text(v(ft, 'x_lo'), yu * 2.3, 'Feed tank', ha='center', va='center', fontsize=fs.F_TICK)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'fig2')
