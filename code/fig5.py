"""Fig. 5: screening of other mixtures.

a     the 40 screened mixtures through three tests
b     entrainer needed: the best amide against the best conventional entrainer
c     total annual cost of RED minus that of the DMSO process at 1 mol% water

Data (in data/): costs/tac_acetone_methanol.csv, costs/tac_by_job_1pct.csv, costs/tac_ethanol_thf.csv,
    screening/amide_mixture_pairs.csv, screening/mixture_tests.csv, screening/mixtures.csv,
    screening/water_miscible_two_by_two.csv
Writes figures/fig5.pdf, .svg and .png.
"""
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Patch, PathPatch, Rectangle
from matplotlib.path import Path as MPath
from matplotlib.ticker import FixedLocator, FuncFormatter
from figure_tools import flow
import figure_tools as tools
from figure_tools import fs, K, T

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 49.8
TOP = 4.8  # frame tops: 3.8 mm below the letters
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
cv = pg.canvas(0, 0, W, H)
PIC_C, ANY_C = fs.BLUES[2], fs.BLUES[0]            # picolinamide (2-cyanopyridine), best of the other amides (selectivity unknown)
WATER = tools.WATER
PIC = '2-cyanopyridine'


sm = rows('screening/mixture_tests.csv')
by_name = {r['mixture']: r for r in sm}
norm = lambda s: s.replace(' / ', '/').replace('tetrahydrofuran', 'THF')
ps = {norm(r['pair']): r for r in rows('screening/mixtures.csv')}
prod = [r for r in rows('screening/amide_mixture_pairs.csv') if r['reaction_class'] == 'nitrile hydration']
assert set(ps) == set(by_name) and len(prod) == 40 * 41
cell = {}                                           # (mixture, nitrile) -> ('no', None) | ('may', None) | ('ok', ratio)
for r in prod:
    m = norm(r['pair'])
    if r['good_enough'] == 'True':
        cell[(m, r['reagent_name'])] = ('ok', float(r['x_worse']) / float(ps[m]['best_conventional_x']))
    elif r['reaches'] == 'True':
        cell[(m, r['reagent_name'])] = ('may', None)
    else:
        cell[(m, r['reagent_name'])] = ('no', None)
nitriles = sorted({r['reagent_name'] for r in prod})
M = list(by_name)
best = {m: min([v[1] for (mm, n), v in cell.items() if mm == m and v[0] == 'ok'], default=np.inf) for m in M}
xconv = {m: float(ps[m]['best_conventional_x']) for m in M if ps[m]['best_conventional_x']}   # none for ethanol/isopropanol
for m, r_ in by_name.items():                       # the two files agree, except for the one product that is not an amide
    if r_['product_needed_x'] and 'epichlorohydrin' not in r_['best_product']:
        assert abs(float(r_['product_needed_x']) - best[m] * xconv[m]) < 6e-4, m
PHASE = lambda m: by_name[m]['water_phase']
dry = set()
for r in rows('screening/water_miscible_two_by_two.csv'):              # water splits off, but stays dissolved in feeds with 1-3 mol% water (Methods)
    dry |= {s.strip() for s in r['dry_feed_only'].split('|') if s.strip()}
assert dry == {'benzene/n-propanol', 'diisopropyl ether/isopropanol', 'n-butanol/toluene'}


# the three tests
works_pic = {m for m in M if cell[(m, PIC)][0] == 'ok'}
ratio_pic = {m: cell[(m, PIC)][1] for m in works_pic}
dissolved = {m for m in M if PHASE(m) == 'homogeneous'} | dry
maybe = {m for m in M if PHASE(m) == 'maybe decantable'}
splits = {m for m in M if PHASE(m) == 'decantable'} - dry
assert (len(dissolved), len(maybe), len(splits)) == (11, 12, 17) and not (dissolved & maybe)
others = maybe | splits
assert min(best[m] for m in others) > 1.0
azeo = {m: by_name[m]['alcohol_water_azeotrope'] for m in dissolved}
assert set(azeo.values()) == {'yes', 'no'}
ALIPH = {'acetonitrile', 'propionitrile', 'acrylonitrile', 'methacrylonitrile', 'isobutyronitrile', 'butyronitrile'}
SHAPE = {'2-cyanopyridine': ('o', 4.0), '2-pyridylacetonitrile': ('^', 4.6), '3-pyridylacetonitrile': ('s', 3.7),
         'aliphatic': ('D', 3.6)}                    # marker, size in points
KEYNAME = {'2-cyanopyridine': '2-Cyanopyridine', '2-pyridylacetonitrile': '2-Pyridylacetonitrile',
           '3-pyridylacetonitrile': '3-Pyridylacetonitrile', 'aliphatic': 'Aliphatic nitriles'}
group = lambda n: 'aliphatic' if n in ALIPH else n
shown = {}                                          # mixture -> [(ratio, group)], what b draws
for m in dissolved:
    pts = [(ratio_pic[m], PIC)] if m in works_pic else []
    g_best = {}
    for (mm, n), v in cell.items():                 # every other amide that needs less than the best conventional entrainer
        if mm == m and n != PIC and v[0] == 'ok' and v[1] < 1.0:
            g = group(n)
            assert g in SHAPE, (m, n)                # a passing nitrile without a shape in the key
            g_best[g] = min(g_best.get(g, np.inf), v[1])
    shown[m] = pts + [(v, g) for g, v in g_best.items()]
key_ = lambda m: min([v for v, _ in shown[m]], default=np.inf)
ROWS = sorted(dissolved, key=lambda m: (not shown[m], not np.isfinite(best[m]) and m not in works_pic, key_(m) if shown[m] else best[m]))
passing = [m for m in ROWS if m in works_pic and ratio_pic[m] < 1 and azeo[m] == 'yes']
assert passing == [] and [m for m in ROWS if m in works_pic and ratio_pic[m] < 1] == ['acetone/methanol']


def pretty(m):
    """name of a mixture as the text writes it, n- and tert- in italics, first letter capital"""
    out = []
    for k, part in enumerate(m.split('/')):
        for pre in ('n-', 'tert-'):
            if part.startswith(pre):
                part = f'$\\mathit{{{pre[:-1]}}}$-' + (part[len(pre):].capitalize() if k == 0 else part[len(pre):])
                break
        else:
            if k == 0:                              # first letter, not the 1,4- of 1,4-dioxane
                i_ = next(i for i, ch in enumerate(part) if ch.isalpha())
                part = part[:i_] + part[i_].upper() + part[i_ + 1:]
        out.append(part)
    return '/'.join(out)


# a: a funnel of dots, one dot per mixture
pg.letter('a', 0.3, 1.0)
ALIPH = {'acetonitrile', 'propionitrile', 'acrylonitrile', 'methacrylonitrile', 'isobutyronitrile', 'butyronitrile'}
SHAPE = {PIC: ('o', 5.0), '3-pyridylacetonitrile': ('s', 4.4), 'aliphatic': ('D', 4.2), '2-pyridylacetonitrile': ('^', 5.2)}
KEYNAME = {PIC: '2-Cyanopyridine', '3-pyridylacetonitrile': '3-Pyridylacetonitrile', 'aliphatic': 'Aliphatic nitriles',
           '2-pyridylacetonitrile': '2-Pyridylacetonitrile'}
group = lambda n: 'aliphatic' if n in ALIPH else n
# test 2 per mixture: 2-cyanopyridine if its amide needs less, else the best of the other nitriles whose amide needs less
t2 = {}
for m in dissolved:
    if m in works_pic and ratio_pic[m] < 1.0:
        t2[m] = (ratio_pic[m], PIC)
    else:
        cand = [(v[1], group(n)) for (mm, n), v in cell.items() if mm == m and n != PIC and v[0] == 'ok' and v[1] < 1.0]
        if cand:
            t2[m] = min(cand)
assert all(g in SHAPE for _, g in t2.values()), t2
FOUR = sorted(t2, key=lambda m: (t2[m][1] != PIC, t2[m][0]))      # 2-cyanopyridine first, then by the amount needed
passes3 = [m for m in FOUR if azeo[m] == 'yes']
assert FOUR[0] == 'acetone/methanol' and azeo['acetone/methanol'] == 'no' and sorted(passes3) == sorted(dry)

# a: the screening as a flow, width = number of mixtures
U = 1.0                                             # mm of width per mixture
XL = 32.5                                           # left edge of the stream; what passes goes straight down along it
NH = 1.0                                            # height of a node bar
G, G2 = 2.2, 1.0                                    # offset of the first failing node from the passing one; between failing nodes
Y0, Y1, Y2, Y3, YE = (TOP + d for d in (0.0, 10.5, 21.0, 31.5, 38.5))   # tops of the node rows
XN, XT = XL - 1.4, XL - 5.6                         # right edges of the numbers and of the words on the left
TEAL_L = fs.mix(WATER, 0.55)                        # water stays dissolved
FAIL_L, FAIL_N = '#EBEBEB', fs.GREY                 # band and bar of the mixtures that fail
OTH_L, OTH_N = fs.BLUES[0], fs.BLUES[1]             # amide of another nitrile: band, bar
START_N = '#737373'


def band(top, bot, ya, yb, fc):
    """band from the segment top at height ya down to the segment bot at yb, its sides cubic curves; returns its centre"""
    (a0, a1), (b0, b1) = top, bot
    ym = (ya + yb) / 2
    v = [(a0, ya), (a0, ym), (b0, ym), (b0, yb), (b1, yb), (b1, ym), (a1, ym), (a1, ya), (a0, ya)]
    c = [MPath.MOVETO] + [MPath.CURVE4] * 3 + [MPath.LINETO] + [MPath.CURVE4] * 3 + [MPath.CLOSEPOLY]
    cv.add_patch(PathPatch(MPath(v, c), fc=fc, ec=fc, lw=0.15, zorder=2))
    return ((a0 + b0) / 2 + (a1 + b1) / 2) / 2, ym


def node(seg, y, fc):
    cv.add_patch(Rectangle((seg[0], y), seg[1] - seg[0], NH, fc=fc, ec='none', lw=0, zorder=3))


def say(x_, y_, s, ha='left'):
    cv.text(x_, y_, s, fontsize=fs.F_TICK, ha=ha, va='center', color=K, linespacing=1.0)


def left(y, job_, cond, n):
    """the test, on the left: the job above, what passes at the height of the bar, and how many pass, next to the stream"""
    if job_:
        say(XT, y - 2.4, job_, 'right')
    say(XT, y, cond, 'right'); say(XN, y, str(n), 'right')


N, n1, n2, n3 = len(M), len(dissolved), len(FOUR), len(passes3)
pic4 = [m for m in FOUR if t2[m][1] == PIC]
oth4 = [m for m in FOUR if t2[m][1] != PIC]
assert pic4 == ['acetone/methanol'] and sorted(oth4) == sorted(passes3) and set(passes3) == dry   # the one with 2-cyanopyridine fails test 3
x = lambda k: XL + k * U
# row 0: all 40
node((x(0), x(N)), Y0, START_N)
left(Y0 + NH / 2, None, 'All mixtures', N)
# row 1, water removal: 11 pass, 12 may split off, 17 split off
yes1 = (x(0), x(n1))
may1 = (x(n1) + G, x(n1 + len(maybe)) + G)
spl1 = (x(n1 + len(maybe)) + G + G2, x(N) + G + G2)
band(yes1, yes1, Y0 + NH, Y1, TEAL_L)
for seg, top, n in ((may1, (x(n1), x(n1 + len(maybe))), len(maybe)), (spl1, (x(n1 + len(maybe)), x(N)), len(splits))):
    say(*band(top, seg, Y0 + NH, Y1, FAIL_L), str(n), 'center')
node(yes1, Y1, WATER); node(may1, Y1, FAIL_N); node(spl1, Y1, FAIL_N)
left(Y1 + NH / 2, 'Water removal', 'Water stays dissolved', n1)
say(sum(may1) / 2, Y1 + NH + 1.9, 'May split off', 'center')
say(sum(spl1) / 2, Y1 + NH + 1.9, 'Splits off', 'center')
# row 2, extractive column: 4 pass (3 with other nitriles, then the one with 2-cyanopyridine), 7 need more
oth2, pic2 = (x(0), x(len(oth4))), (x(len(oth4)), x(n2))
no2 = (x(n2) + G, x(n1) + G)
band(oth2, oth2, Y1 + NH, Y2, OTH_L)
band(pic2, pic2, Y1 + NH, Y2, PIC_C)
say(*band((x(n2), x(n1)), no2, Y1 + NH, Y2, FAIL_L), str(n1 - n2), 'center')
node(oth2, Y2, OTH_N); node(pic2, Y2, PIC_C); node(no2, Y2, FAIL_N)
left(Y2 + NH / 2, 'Extractive column', 'Amide needs less', n2)
say(no2[1] + 1.5, Y2 + NH / 2, 'Amide needs more')
# row 3, alcohol column: the three with other nitriles pass, acetone/methanol (2-cyanopyridine) has no azeotrope
no3 = (pic2[0] + G, pic2[1] + G)
band(oth2, oth2, Y2 + NH, Y3, OTH_L)
band(pic2, no3, Y2 + NH, Y3, PIC_C)
node(oth2, Y3, OTH_N); node(no3, Y3, FAIL_N)
left(Y3 + NH / 2, 'Alcohol column', 'Alcohol–water azeotrope', n3)
say(no3[1] + 1.5, Y3 + NH / 2 - 1.2, 'No azeotrope: acetone/methanol,')
say(no3[1] + 1.5, Y3 + NH / 2 + 1.2, 'with 2-cyanopyridine')
# the three that pass all tests: what they have in common on the left, their names on the right
band(oth2, oth2, Y3 + NH, YE, OTH_L)
node(oth2, YE, OTH_N)
say(XT, YE + NH / 2 - 1.2, 'Other nitriles,', 'right'); say(XT, YE + NH / 2 + 1.2, 'dry feeds only', 'right')
nm = [pretty(m) for m in sorted(passes3, key=lambda m: t2[m][0])]
for k, s in enumerate(nm):
    say(oth2[1] + 1.5, YE + NH / 2 + 2.4 * (k - 1), s)

# b: the second test as data, one point per mixture
B = (95.0, TOP, 34.0, 34.0)
bx = pg.axis(*B); pg.letter('b', B[0] - 14.4, 1.0)            # over the left edge of the y title
pts = [m for m in M if np.isfinite(best[m]) and m in xconv]
assert len(pts) == 26 and len(M) - len(pts) == 14       # the text: in 14 mixtures no amide reaches the target
xb_ = {m: xconv[m] for m in pts}
yb_ = {m: best[m] * xconv[m] for m in pts}              # the best amide of the 41 nitriles
cls = lambda m: 'fail1' if m not in dissolved else ('pic' if m in pic4 else ('oth' if m in oth4 else 'pass1'))
assert {m for m in pts if yb_[m] < xb_[m]} == set(FOUR)  # below the diagonal: exactly the four of a
STY = {'fail1': dict(mfc='white', mec=fs.GREY), 'pass1': dict(mfc=WATER, mec=K), 'oth': dict(mfc=OTH_L, mec=K),
       'pic': dict(mfc=PIC_C, mec=K)}
for z, c in enumerate(('fail1', 'pass1', 'oth', 'pic')):
    ms_ = [m for m in pts if cls(m) == c]
    bx.plot([xb_[m] for m in ms_], [yb_[m] for m in ms_], ls='none', marker='o', ms=3.8, mew=fs.LW_EDGE, zorder=4 + z,
            **STY[c])
LIM = 0.8
bx.plot([0, LIM], [0, LIM], ls=(0, (1.2, 1.2)), color='#595959', lw=0.6, zorder=2)
bx.set_xlim(0, LIM); bx.set_ylim(0, LIM)
for ax_ in (bx.xaxis, bx.yaxis):
    ax_.set_major_locator(FixedLocator([0, 0.2, 0.4, 0.6, 0.8]))
    ax_.set_major_formatter(FuncFormatter(lambda v, p: f'{v:.1f}'))          # one decimal, 0.0 included
bx.set_xlabel('Best conventional entrainer\nneeded (mole fraction)')
bx.set_ylabel('Best amide needed\n(mole fraction)'); fs.ylab(bx, B[2], off_mm=9.0)
n_up, n_lo = sum(yb_[m] > xb_[m] for m in pts), sum(yb_[m] < xb_[m] for m in pts)
assert (n_up, n_lo) == (len(pts) - len(FOUR), len(FOUR))
bx.text(0.02, LIM - 0.02, f'Amide needs more ({n_up})', fontsize=fs.F_TICK, ha='left', va='top', color=K)
bx.text(LIM - 0.02, 0.035, f'Amide needs less ({n_lo})', fontsize=fs.F_TICK, ha='right', va='bottom', color=K)
for m, xy in (('ethanol/THF', (0.02, 0.52)), ('acetone/methanol', (0.34, 0.15))):
    t_ = bx.annotate(pretty(m), xy=(xb_[m], yb_[m]), xytext=xy, fontsize=fs.F_TICK, color=K, va='center',
                     ha='left', arrowprops=dict(arrowstyle='-', color=K, lw=0.5, shrinkA=0.5, shrinkB=2.2), zorder=9)

# c: RED minus the DMSO process by job, at 1 mol% water
C = (W - 1.5 - 32.5, TOP, 32.5, 34.0)
cx = pg.axis(*C); pg.letter('c', C[0] - 11.6, 1.0)            # over the left edge of the row names
byj = {}
for r in rows('costs/tac_by_job_1pct.csv'):
    byj.setdefault(r['mixture'], {})[r['job']] = r
MIXC = (('Ethanol/THF', fs.LIGHT), ('Acetone/methanol', PIC_C))
GROUPS = tools.JOBS + ('Total',)
tot1 = {r['feed_water_mol_pct']: r for r in rows('costs/tac_ethanol_thf.csv')}['1']
tot2 = {r['feed_water_mol_pct']: r for r in rows('costs/tac_acetone_methanol.csv')}['1']
TOT = {'Ethanol/THF': float(tot1['RED_kUSD_per_yr']) - float(tot1['DMSO_kUSD_per_yr']),
       'Acetone/methanol': float(tot2['RED_kUSD_per_yr']) - float(tot2['DMSO_kUSD_per_yr'])}
diff = {}
for mix, _ in MIXC:
    d_ = [float(byj[mix][tools.JOB_FILE[j]]['RED_minus_DMSO_kUSD_per_yr']) for j in tools.JOBS]
    assert abs(sum(d_) - TOT[mix]) < 1.0, mix         # the jobs add up to the total
    diff[mix] = d_ + [TOT[mix]]
YC = [0.0, 1.0, 2.0, 3.3]                           # the total a little apart
BWD, OFF = 0.36, 0.2
for k, g in enumerate(GROUPS):
    for (mix, col), dy in zip(MIXC, (-OFF, OFF)):
        v = diff[mix][k]
        cx.add_patch(Rectangle((min(0, v), YC[k] + dy - BWD / 2), abs(v), BWD, fc=col, ec=K, lw=fs.LW_EDGE, zorder=3))
    if abs(diff['Ethanol/THF'][k]) < 1.0:            # a bar too short to see: say it is zero
        cx.text(6, YC[k] - OFF, '0', fontsize=fs.F_TICK, ha='left', va='center', zorder=5)
    v = diff['Acetone/methanol'][k]                 # the mixture of this figure, its numbers
    cx.text(v + (6 if v >= 0 else -6), YC[k] + OFF, f'{v:+.0f}'.replace('-', '−'), fontsize=fs.F_TICK,
            ha='left' if v >= 0 else 'right', va='center', zorder=5)
cx.plot([0, 0], [YC[0] - 0.55, YC[-1] + 0.6], color=K, lw=fs.LW_AX, zorder=4, solid_capstyle='butt')   # stops below the key
cx.set_ylim(YC[-1] + 0.6, -1.55)                  # room at the top for the key
cx.yaxis.set_major_locator(FixedLocator(YC)); cx.set_yticklabels([g.replace(' ', '\n') for g in GROUPS]); tools.no_tick_marks(cx, 'y')
cx.set_xlim(-165, 175); cx.xaxis.set_major_locator(FixedLocator([-100, 0, 100])); cx.xaxis.set_major_formatter(fs.THOUSANDS)
cx.set_xlabel('RED minus DMSO process\n(thousand US\\$ per year)')
fs.legend(cx, [Patch(fc=c_, ec=K, lw=fs.LW_EDGE) for _, c_ in MIXC], [m for m, _ in MIXC], loc='upper right',
          bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'fig5')
