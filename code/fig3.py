"""Fig. 3: selectivity required of a reagent.

a     selectivity that one stage needs to remove a share of the water while losing 10, 1 or 0.1 % of the alcohol
b     alcohol lost in the 26 simulations of Fig. 1c-e against the loss of one stage
c     the eight classes of reaction that industry uses to consume water

Data (in data/): published_designs/alcohol_lost_vs_selectivity.csv, selectivity/reaction_classes.csv,
    selectivity/selectivity_markers.csv
Writes figures/fig3.pdf, .svg and .png.
"""
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FixedLocator
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
TOP, AH = 4.8, 48.0                                  # top of the axes and their height, the same in all three panels
W, H = fs.W2, 62.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
ORANGES = [to_rgb(fs.ORANGE), fs.mix(fs.ORANGE, .35), fs.mix(fs.ORANGE, .65)]   # the three published designs
WHITE_DOT = dict(ls='none', marker='o', ms=4.4, mfc='white', mec=K, mew=0.8, zorder=6)


mk = {r['marker']: r for r in rows('selectivity/selectivity_markers.csv')}
eo = mk['ethylene oxide, measured']; s0, s1 = float(eo['selectivity_from']), float(eo['selectivity_to'])
cn = float(mk['2-cyanopyridine, alcohol reaction not detected']['selectivity'])

# a: the selectivity needed, against what the reagents have
A = (12.5, TOP, 48.0, AH)
ax = pg.axis(*A); pg.letter('a', 0.3, 1.0)
n = np.linspace(1.0, 4.0, 300)                       # -log10(1 - X): 1 = 90 %, 4 = 99.99 % of the water removed
need = lambda L, x_=n: np.asarray(x_) * np.log(10) / -np.log(1 - L)    # ln(1 - X) / ln(1 - L)
LOSSES = (0.10, 0.01, 0.001)
ax.set_xlim(1, 4); ax.xaxis.set_major_locator(FixedLocator([1, 2, 3, 4])); ax.set_xticklabels(['90', '99', '99.9', '99.99'])
tools.decade_axis(ax, 'y', 0.1, 1e5, tools.SEL_LABELS)
ax.set_xlabel('Water removed (%)'); ax.set_ylabel('Selectivity (water over alcohol)'); fs.ylab(ax, A[2], off_mm=10.0)
ax.axhspan(s0, s1, color=tools.EO_BAND, lw=0, zorder=1)  # measured range: band
ax.plot([1.0, 4.0], [cn, cn], color=fs.BLUE, lw=tools.LW_LINE4, zorder=3)  # the bound at every share of water removed
XA_ = 3.86
ax.plot([XA_], [cn], ls='none', marker='s', ms=4.4, mfc='white', mec=fs.BLUE, mew=1.0, zorder=7)
ax.annotate('', xy=(XA_, cn * 3.0), xytext=(XA_, cn * 1.32), zorder=6,     # from the top edge of the square
            arrowprops=dict(arrowstyle='-|>', mutation_scale=5, lw=fs.LW_AX, color=fs.BLUE, shrinkA=0, shrinkB=0))
curves = []
for L_ in LOSSES:
    ax.plot(n, need(L_), color=K, lw=fs.LW_FIT, zorder=4)
    curves.append((n, need(L_)))
# reagents named at the right, above what they have
t_cn = ax.text(XA_ - 0.15, cn * 1.75, '2-Cyanopyridine', ha='right', va='center', fontsize=fs.F_TICK, zorder=8)
t_eo = ax.text(3.92, s1 * 1.75, 'Ethylene oxide', ha='right', va='center', fontsize=fs.F_TICK, zorder=8)   # 1.3 mm inside the frame
# each line named at its left end, the baseline just above the line where the label ends (the lines rise to the right)
pg.fig.canvas.draw(); _r = pg.fig.canvas.get_renderer()
inv = ax.transData.inverted()
for L_ in LOSSES:
    t = ax.text(1.06, 1.0, f'{100 * L_:g}% lost', ha='left', va='baseline', fontsize=fs.F_TICK, zorder=8)
    bb = t.get_window_extent(_r)
    x_end = inv.transform((bb.x1, bb.y0))[0]
    y_disp = ax.transData.transform((x_end, need(L_, x_end)))[1] + 0.85 / 25.4 * pg.fig.dpi     # baseline 0.85 mm above the line
    t.set_y(inv.transform((0, y_disp))[1])
# the two targets: white circles with their values, below the line and to the right
for X_, L_ in ((0.99, 0.01), (0.998, 0.001)):
    xn = -np.log10(1 - X_); s_ = np.log(1 - X_) / np.log(1 - L_)
    ax.plot([xn], [s_], **WHITE_DOT)
    ax.text(xn + 0.07, s_ / 2.4, f'{s_:,.0f} needed', ha='left', va='center', fontsize=fs.F_TICK, zorder=8)

# b: the law against the rigorous column simulations
B = (76.0, TOP, AH, AH)
bx = pg.axis(*B); pg.letter('b', B[0] - 9.2, 1.0)
asp = rows('published_designs/alcohol_lost_vs_selectivity.csv')
DES = ('ethanol/THF design', 'acetonitrile/isopropanol design', 'ethanol/tert-butanol design')
LAB = ('Ethanol/THF', 'Acetonitrile/isopropanol', r'Ethanol/$\mathit{tert}$-butanol')
MK = ('o', 's', '^')
lo_, hi_ = 0.03, 100
xx = np.array([lo_, hi_])
bx.plot(xx, xx, zorder=1, **fs.ONE2ONE)
for f_ in (2.0, 0.5):
    bx.plot(xx, xx * f_, zorder=1, **fs.REF)
ratio_all = []
for des, col, m in zip(DES, ORANGES, MK):
    sub = [r for r in asp if r['design'] == des]
    S = np.array([float(r['selectivity']) for r in sub]); Xc = np.array([float(r['water_conversion_pct']) for r in sub]) / 100
    La = np.array([float(r['alcohol_lost_pct_of_feed_alcohol']) for r in sub])
    Lp = 100 * (1 - (1 - Xc) ** (1 / S))                 # one stage at the same selectivity and water conversion
    bx.plot(Lp, La, ls='none', marker=m, ms=4.0, mfc=col, mec=K, mew=fs.LW_EDGE, zorder=4)
    ratio_all += list(La / Lp)
tools.decade_axis(bx, 'x', lo_, hi_); tools.decade_axis(bx, 'y', lo_, hi_)
# y title 1.5 mm from the tick labels, as in a
bx.set_xlabel('Alcohol lost, one stage (%)'); bx.set_ylabel('Alcohol lost, column (%)'); fs.ylab(bx, B[2], off_mm=6.8)
hd = [Line2D([], [], ls='none', marker=m, ms=4.0, mfc=c, mec=K, mew=fs.LW_EDGE) for m, c in zip(MK, ORANGES)]
fs.legend(bx, hd, list(LAB), loc='upper left', handletextpad=0.2, borderaxespad=0.5, labelspacing=0.35)   # 1.6 mm inside the frame

# c: the eight industrial water-consuming reactions, as attacks
cv = pg.canvas(0, 0, W, H)                           # page coordinates in mm, y down
PT = 25.4 / 72
FS_C, FS_N = fs.F_TICK, tools.F_UNIT
CAP_N = 0.716 * FS_N * PT


def tw(s, size, bold=False):
    t = pg.fig.text(0, 0, s, fontsize=size, fontweight='bold' if bold else 'normal')
    w = t.get_window_extent(_r).width / pg.fig.dpi * 25.4
    t.remove()
    return w


def Tc(x, y, s, size=FS_C, bold=False, ha='left', va='baseline', **kw):
    return cv.text(x, y, s, fontsize=size, fontweight='bold' if bold else 'normal', ha=ha, va=va, color=K, zorder=5, **kw)


S3 = np.sqrt(3) / 2
R5 = 1 / (2 * np.sin(np.radians(36)))
LB, RLAB, DBL = 2.1, 0.95, 0.36                     # bond 2.1 mm, bonds stop 0.1 mm clear of the 6 pt atom letters; fits a row of 6 mm
MOL = {
    'Ethylene oxide': ([(-.5, 0, None), (.5, 0, None), (0, S3, 'O')], [(0, 1, 1), (1, 2, 1), (2, 0, 1)]),
    'Ethylene carbonate': ([(R5, 0, None), (R5 * np.cos(np.radians(72)), R5 * np.sin(np.radians(72)), 'O'),
                            (R5 * np.cos(np.radians(144)), R5 * np.sin(np.radians(144)), None),
                            (R5 * np.cos(np.radians(216)), R5 * np.sin(np.radians(216)), None),
                            (R5 * np.cos(np.radians(288)), R5 * np.sin(np.radians(288)), 'O'), (R5 + 1, 0, 'O')],
                           [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 0, 1), (0, 5, 2)]),
    'Propene': ([(0, 0, None), (S3, .5, None), (2 * S3, 0, None)], [(0, 1, 2), (1, 2, 1)]),
    'Acetic anhydride': ([(0, 0, None), (S3, .5, None), (2 * S3, 0, 'O'), (3 * S3, .5, None), (4 * S3, 0, None),
                          (S3, 1.5, 'O'), (3 * S3, 1.5, 'O')], [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (1, 5, 2), (3, 6, 2)]),
    'Methyl acetate': ([(0, 0, None), (S3, .5, None), (2 * S3, 0, 'O'), (3 * S3, .5, None), (S3, 1.5, 'O')],
                       [(0, 1, 1), (1, 2, 1), (2, 3, 1), (1, 4, 2)]),
    'Methylal': ([(0, 0, None), (S3, .5, 'O'), (2 * S3, 0, None), (3 * S3, .5, 'O'), (4 * S3, 0, None)],
                 [(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1)]),
    'Acrolein': ([(0, 0, None), (S3, .5, None), (2 * S3, 0, None), (3 * S3, .5, 'O')], [(0, 1, 2), (1, 2, 1), (2, 3, 2)]),
}
ring6 = [(np.cos(np.radians(a_)), np.sin(np.radians(a_)), 'N' if a_ == 300 else None) for a_ in (0, 60, 120, 180, 240, 300)]
MOL['2-Cyanopyridine on CeO$_2$'] = (ring6 + [(2, 0, None), (2.9, 0, 'N')],
                                     [(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1), (0, 6, 1), (6, 7, 3)])


def mol_xy(name, l=LB):
    """atom positions (mm, y down, centred on the bounding box of atoms and labels), labels, and the box size"""
    at, _ = MOL[name]
    xy = np.array([(a_[0], -a_[1]) for a_ in at], float) * l
    lab = [a_[2] for a_ in at]
    half = [(tw(t, FS_N) / 2, CAP_N / 2) if t else (0, 0) for t in lab]
    x0 = min(x - h[0] for (x, _), h in zip(xy, half)); x1 = max(x + h[0] for (x, _), h in zip(xy, half))
    y0 = min(y - h[1] for (_, y), h in zip(xy, half)); y1 = max(y + h[1] for (_, y), h in zip(xy, half))
    return xy - [(x0 + x1) / 2, (y0 + y1) / 2], lab, (x1 - x0, y1 - y0)


def draw_mol(name, xc, yc):
    xy, lab, _ = mol_xy(name)
    xy = xy + [xc, yc]
    bd = MOL[name][1]
    ring_c = xy[:6].mean(axis=0) if name.startswith('2-Cyano') else None
    for i, j, order in bd:
        p, q = xy[i], xy[j]; v_ = q - p; u = v_ / np.hypot(*v_); nrm = np.array([-u[1], u[0]])
        a_ = p + u * (RLAB if lab[i] else 0.0); b_ = q - u * (RLAB if lab[j] else 0.0)
        if order == 1:
            offs = [0.0]
        elif order == 3:
            offs = [-DBL * .85, 0.0, DBL * .85]
        elif ring_c is not None and i < 6 and j < 6:      # aromatic double bond: inner line, shortened
            if np.dot(ring_c - (p + q) / 2, nrm) < 0:
                nrm = -nrm
            cv.plot([a_[0], b_[0]], [a_[1], b_[1]], color=K, lw=fs.LW_AX, solid_capstyle='round', zorder=5)
            sh = 0.18 * LB
            a2 = p + u * max(sh, RLAB if lab[i] else 0) + nrm * DBL * 1.3
            b2 = q - u * max(sh, RLAB if lab[j] else 0) + nrm * DBL * 1.3
            cv.plot([a2[0], b2[0]], [a2[1], b2[1]], color=K, lw=fs.LW_AX, solid_capstyle='round', zorder=5)
            continue
        else:
            offs = [-DBL / 2, DBL / 2]
        for o in offs:
            cv.plot([a_[0] + nrm[0] * o, b_[0] + nrm[0] * o], [a_[1] + nrm[1] * o, b_[1] + nrm[1] * o], color=K, lw=fs.LW_AX,
                    solid_capstyle='round', zorder=5)
    for (x, y), t in zip(xy, lab):
        if t:
            Tc(x, y + CAP_N / 2, t, size=FS_N, ha='center')


# rows: ethylene oxide first (the reagent of the published designs), 2-cyanopyridine last (the exception)
ORDER = ['Ethylene oxide', 'Ethylene carbonate', 'Propene', 'Acetic anhydride', 'Methyl acetate', 'Methylal', 'Acrolein',
         '2-Cyanopyridine on CeO$_2$']
rc = {r['reaction_class']: r for r in rows('selectivity/reaction_classes.csv')}
CLASS_OF = {'Ethylene oxide': 'epoxide hydration', 'Ethylene carbonate': 'cyclic carbonate hydrolysis', 'Propene': 'olefin hydration (acid)',
            'Acetic anhydride': 'anhydride hydrolysis', 'Methyl acetate': 'ester hydrolysis (acid)', 'Methylal': 'acetal hydrolysis (acid)',
            'Acrolein': 'unsaturated aldehyde hydration (acid)', '2-Cyanopyridine on CeO$_2$': 'nitrile hydration'}
assert set(CLASS_OF.values()) == set(rc), set(CLASS_OF.values()) ^ set(rc)
ALC = {k: rc[CLASS_OF[k]]['also_reacts_with_alcohols'].strip().lower() == 'yes' for k in ORDER}
NAME = {k: k for k in ORDER}
NMAX = tw('2-Cyanopyridine', FS_C)                    # the widest single word sets the column of names
for k in ORDER:                                       # longer names break into two lines
    if tw(k, FS_C) > NMAX + 0.05 and ' ' in k:
        a_, b_ = k.split(' ', 1); NAME[k] = a_ + '\n' + b_
NW = max(max(tw(s, FS_C) for s in NAME[k].split('\n')) for k in ORDER)
SW_ = max(mol_xy(k)[2][0] for k in ORDER)             # widest structure
BWD, ARW, G1, G2 = 5.5, 3.5, 0.7, 1.3                 # band width, arrow length (with head), gaps (arrows 0.7 mm shorter for the larger structures)
XAB1 = W - 3.0                                        # right edge of the alcohol band (the formula under it stays 1 mm inside the page)
total = 2 * BWD + 2 * ARW + 2 * G1 + SW_ + G2 + NW
XWB0 = XAB1 - total; XWB1 = XWB0 + BWD                # water band
XS = XWB1 + ARW + G1 + SW_ / 2                        # centre of the structures
XN = XS + SW_ / 2 + G2                                # start of the names
XR0 = XN + NW + G1; XAB0 = XR0 + ARW                  # right arrows end on the alcohol band
RH = AH / len(ORDER)
BAND = dict(boxstyle='round,pad=0,rounding_size=1.0', ec='none', zorder=1)
cv.add_patch(FancyBboxPatch((XWB0, TOP), BWD, AH, fc=fs.mix(fs.TEAL, .84), **BAND))
cv.add_patch(FancyBboxPatch((XAB0, TOP), BWD, AH, fc='#E3E3E3', **BAND))
ARROW_C = {'Ethylene oxide': fs.ORANGE, '2-Cyanopyridine on CeO$_2$': fs.BLUE}
for i, k in enumerate(ORDER):
    y = TOP + RH * (i + 0.5)
    draw_mol(k, XS, y)
    cv.text(XN, y, NAME[k], fontsize=FS_C, ha='left', va='center', color=K, linespacing=1.05, zorder=5)
    col = ARROW_C.get(k, fs.GREY)
    tools.flow(cv, [(XWB1 + ARW, y), (XWB1, y)], col)            # attacks the water
    if ALC[k]:
        tools.flow(cv, [(XR0, y), (XAB0, y)], col)                # attacks the alcohol
pg.letter('c', XWB0 - 2.6, 1.0)

# names of the bands, level with the tick labels (formula) and the axis labels (name) of a and b
pg.fig.canvas.draw()
def base_mm(t):
    """baseline of a one-line text, mm from the top of the page: the top of its box plus the height of the box above the
    baseline, which matplotlib makes the same for every one-line text of a size (it pads the box to the metrics of 'lp')"""
    probe = pg.fig.text(0, 0.5, 'H', fontsize=t.get_fontsize(), va='baseline')
    above = probe.get_window_extent(_r).y1 - 0.5 * pg.fig.bbox.height
    probe.remove()
    return H - (t.get_window_extent(_r).y1 - above) / pg.fig.dpi * 25.4
y_tick = base_mm([t for t in ax.get_xticklabels() if t.get_text()][0])
y_lab = base_mm(ax.xaxis.label)
CAP_C = 0.716 * FS_C * PT


def formula(xc, y, atoms):
    """a short formula with bonds, centred on xc, baseline y; the O-H bond in bold"""
    gap, bond = 0.3, 1.2
    w = sum(tw(s_, FS_C, b) for s_, b in atoms) + (len(atoms) - 1) * (2 * gap + bond)
    x = xc - w / 2
    for i, (s_, b) in enumerate(atoms):
        wd = tw(s_, FS_C, b); Tc(x, y, s_, bold=b); x += wd
        if i < len(atoms) - 1:
            bold = b and atoms[i + 1][1]
            yb = y - CAP_C / 2
            cv.plot([x + gap, x + gap + bond], [yb, yb], color=K, lw=tools.LW_LINE4 if bold else fs.LW_EDGE, solid_capstyle='butt', zorder=5)
            x += 2 * gap + bond
    return xc - w / 2, xc + w / 2


xw = (XWB0 + XWB1) / 2; xa_ = (XAB0 + XAB1) / 2
ext_w = formula(xw, y_tick, [('H', True), ('O', True), ('H', True)])
ext_a = formula(xa_, y_tick, [('R', False), ('O', True), ('H', True)])
Tc(xw, y_lab, 'Water', size=fs.F_LAB, ha='center'); Tc(xa_, y_lab, 'Alcohol', size=fs.F_LAB, ha='center')

pg.fig.canvas.draw()
tops = {nm: round(base_mm(t), 2) for nm, t in (('a tick', [t for t in ax.get_xticklabels() if t.get_text()][0]),
                                                ('b tick', [t for t in bx.get_xticklabels() if t.get_text()][0]),
                                                ('a label', ax.xaxis.label), ('b label', bx.xaxis.label))}
tops.update({'c formula': round(y_tick, 2), 'c name': round(y_lab, 2)})
fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'fig3')
