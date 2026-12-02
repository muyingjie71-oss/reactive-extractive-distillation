"""Extended Data Fig. 4: screening route to the 40 mixtures of Fig. 5.

Data (in data/): screening/mixture_library.csv, screening/screened_mixtures.csv, screening/screening_route.csv
Writes figures/extended_data_fig4.pdf, .svg and .png.
"""
import csv
from pathlib import Path
import matplotlib
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 37.0
pg = fs.Page(W, H)
cv = pg.canvas(0, 0, W, H)

# the counts, from the data
lib = list(csv.DictReader(open(DATA / 'screening/mixture_library.csv', encoding='utf-8')))
scr = list(csv.DictReader(open(DATA / 'screening/screened_mixtures.csv', encoding='utf-8')))
fun = {r['step']: r for r in csv.DictReader(open(DATA / 'screening/screening_route.csv', encoding='utf-8'))}
N0 = len(lib)
N1 = int([r for k, r in fun.items() if k.startswith('organic pairs that already contain water')][0]['main'])
r2 = fun['hard to separate and water hard to remove']; M2, B2 = int(r2['main']), int(r2['borderline'])
r3 = fun['with a reaction that spares the alcohol (nitrile hydration)']; M3, B3 = int(r3['main']), int(r3['borderline'])
assert (N0, N1, M2, B2, M3, B3) == (112, 71, 39, 6, 34, 6), (N0, N1, M2, B2, M3, B3)
assert len(scr) == M2 + B2, len(scr)                  # the 39 + 6 of the Supplementary Data
N2, N3 = M2 + B2, M3 + B3

U = 0.8                                             # mm of width per mixture
XL = 39.5                                           # left edge of the stream
NH = 1.0                                            # height of a node bar
G = 2.2                                             # offset of a failing node from the passing one
Y0, Y1, Y2, Y3 = 3.1, 12.6, 22.1, 31.6              # tops of the node rows
XN, XT = XL - 1.4, XL - 9.5                         # right edges of the numbers and of the words on the left
PASS_B, PASS_N = '#CCCCCC', '#737373'
BORD_B, BORD_N = '#DFDFDF', '#BDBDBD'               # the 6 borderline mixtures
FAIL_B, FAIL_N = '#EBEBEB', fs.GREY  # what fails


def band(top, bot, ya, yb, fc):
    """band from segment top at height ya down to segment bot at yb, sides cubic curves; returns its centre"""
    (a0, a1), (b0, b1) = top, bot
    ym = (ya + yb) / 2
    v = [(a0, ya), (a0, ym), (b0, ym), (b0, yb), (b1, yb), (b1, ym), (a1, ym), (a1, ya), (a0, ya)]
    c = [MPath.MOVETO] + [MPath.CURVE4] * 3 + [MPath.LINETO] + [MPath.CURVE4] * 3 + [MPath.CLOSEPOLY]
    cv.add_patch(PathPatch(MPath(v, c), fc=fc, ec=fc, lw=0.15, zorder=2))
    return ((a0 + b0) / 2 + (a1 + b1) / 2) / 2, ym


def node(seg, y, fc):
    cv.add_patch(Rectangle((seg[0], y), seg[1] - seg[0], NH, fc=fc, ec='none', lw=0, zorder=3))


def say(x_, y_, s, ha='left', va='center'):
    """one text per line, 2.4 mm apart and centred on y_ (matplotlib's multi-line layout spaces
    the lines by their ink, 5.8-7.1 pt apart)"""
    lines = s.split('\n')
    for k, ln in enumerate(lines):
        cv.text(x_, y_ + 2.4 * (k - (len(lines) - 1) / 2), ln, fontsize=fs.F_TICK, ha=ha, va=va, color=K)


def left(y, lines, n):
    """what passes, on the left, and how many, next to the stream"""
    say(XT, y, lines, 'right'); say(XN, y, n, 'right')


x = lambda k: XL + k * U
# row 0: all 112
node((x(0), x(N0)), Y0, PASS_N)
left(Y0 + NH / 2, 'Ternary mixtures with\npublished separation studies', str(N0))
# row 1: 71 pair two organic components with water
f1 = (x(N1) + G, x(N0) + G)
band((x(0), x(N1)), (x(0), x(N1)), Y0 + NH, Y1, PASS_B)
say(*band((x(N1), x(N0)), f1, Y0 + NH, Y1, FAIL_B), str(N0 - N1), 'center')
node((x(0), x(N1)), Y1, PASS_N); node(f1, Y1, FAIL_N)
left(Y1 + NH / 2, 'Two organic components\nwith water', str(N1))
say(f1[1] + 1.5, Y1 + NH / 2, 'No water (40), or one component\nis hydrogen chloride (1)')
# row 2: hard to separate and water hard to remove, 39 + 6 borderline; ordered 34 | 6 borderline | 5 acetonitrile
main_ok, bord, acn = (x(0), x(M3)), (x(M3), x(M3 + B2)), (x(M3 + B2), x(N2))
f2 = (x(N2) + G, x(N1) + G)
band(main_ok, main_ok, Y1 + NH, Y2, PASS_B); band(bord, bord, Y1 + NH, Y2, BORD_B); band(acn, acn, Y1 + NH, Y2, PASS_B)
say(*band((x(N2), x(N1)), f2, Y1 + NH, Y2, FAIL_B), str(N1 - N2), 'center')
node(main_ok, Y2, PASS_N); node(bord, Y2, BORD_N); node(acn, Y2, PASS_N); node(f2, Y2, FAIL_N)
left(Y2 + NH / 2, 'Hard to separate,\nwater hard to remove', f'{M2} + {B2}')
say(f2[1] + 1.5, Y2 + NH / 2, 'Easy to separate,\nor water easy to remove')
# row 3: a water-consuming reaction spares both components, 34 + 6
f3 = (x(M3 + B3) + G, x(N2) + G)
band(main_ok, main_ok, Y2 + NH, Y3, PASS_B); band(bord, bord, Y2 + NH, Y3, BORD_B)
say(*band(acn, f3, Y2 + NH, Y3, FAIL_B), str(N2 - N3), 'center')
node(main_ok, Y3, PASS_N); node(bord, Y3, BORD_N); node(f3, Y3, FAIL_N)
left(Y3 + NH / 2, 'A reaction removes water\nand spares both components', f'{M3} + {B3}')
say(f3[1] + 1.5, Y3 + NH / 2, 'Acetonitrile with an alcohol')
say(x(M3 + B3 / 2), Y3 + NH + 1.9, f'Borderline ({B3})', 'center')


fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig4')
