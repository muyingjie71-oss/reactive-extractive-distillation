"""Extended Data Fig. 1: our simulations reproduce the published RED designs.

a     reboiler duties, simulated against published
b     product purities, simulated against published

Data (in data/): published_designs/reproduction.csv
Writes figures/extended_data_fig1.pdf, .svg and .png.
"""
from pathlib import Path
import matplotlib
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 84.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
T1, S = 4.8, 70.0                                   # top of the axes and side of the square panels (mm)
A = (13.8, T1, S, S); B = (103.8, T1, S, S)         # letters 13.5 mm left of each frame, 20 mm between the panels
ORANGES = [to_rgb(fs.ORANGE), fs.mix(fs.ORANGE, .35), fs.mix(fs.ORANGE, .65)]  # the three published designs
DESIGNS = (('ethanol/THF design', 'Ethanol/THF', 'o', 4.0, ORANGES[0]),
           ('acetonitrile/isopropanol design', 'Acetonitrile/isopropanol', 's', 4.0, ORANGES[1]),
           ('ethanol/tert-butanol design', r'Ethanol/$\mathit{tert}$-butanol', '^', 4.0, ORANGES[2]))
DIAG = dict(ls=(0, (1.2, 1.2)), color=fs.DARK, lw=fs.LW_REF, zorder=2)  # y = x


rep = rows('published_designs/reproduction.csv')
assert {r['design'] for r in rep} == {d[0] for d in DESIGNS} and len(rep) == 15
duty = {d[0]: [(float(r['published']), float(r['reproduced'])) for r in rep if r['design'] == d[0] and r['unit'] == 'kW'] for d in DESIGNS}
pur = {d[0]: [(float(r['published']), float(r['reproduced'])) for r in rep if r['design'] == d[0] and r['unit'] == 'mol%'] for d in DESIGNS}
assert all(len(v) == 2 for v in duty.values()) and all(len(v) == 3 for v in pur.values())
dev_duty = [100 * (y / x - 1) for v in duty.values() for x, y in v]
dev_pur = [y - x for v in pur.values() for x, y in v]
assert max(abs(d) for d in dev_duty) < 2.0                 # Methods: the reboiler duties to within 2%
assert max(abs(d) for d in dev_pur) <= 0.15 + 1e-9         # and the purities to within 0.15 percentage points
assert all(d < 0 for d in dev_pur)                          # every reproduced purity is a little lower

ax_a, ax_b = pg.axis(*A), pg.axis(*B)
pg.letter('a', A[0] - 13.5, 1.0); pg.letter('b', B[0] - 13.5, 1.0)


def parity(ax, data, lo, hi, ticks, fmt, xlim=None, ylim=None):
    ax.plot([lo, hi], [lo, hi], **DIAG)
    for key, _, mk, ms, col in DESIGNS:
        xs, ys = zip(*data[key])
        ax.plot(xs, ys, ls='none', marker=mk, ms=ms, mfc=col, mec=K, mew=fs.LW_EDGE, zorder=5)
    ax.set_xlim(*(xlim or (lo, hi))); ax.set_ylim(*(ylim or (lo, hi))); ax.set_aspect('equal', adjustable='box')
    for axis, t in zip((ax.xaxis, ax.yaxis), ticks if isinstance(ticks, tuple) else (ticks, ticks)):
        axis.set_major_locator(FixedLocator(t)); axis.set_major_formatter(fmt)


def zoom(ax, box, data, lo, hi, at, side, ticks, fmt):
    """dashed box [x0, x1] x [y0, y1] (equal spans) in ax, magnified by tools.zoom in a square inset of `side` mm whose
    lower-left corner is `at` mm from the lower-left corner of the frame of ax. No leader lines: each panel has one
    box, with its inset just below it. Returns the magnification."""
    (x0, x1), (y0, y1) = box
    assert abs((x1 - x0) - (y1 - y0)) < 1e-9
    for key, *_ in DESIGNS:                                       # every point near the box lies inside it
        for x, y in data[key]:
            if x0 - (x1 - x0) / 4 < x < x1 + (x1 - x0) / 4 and y0 - (y1 - y0) / 4 < y < y1 + (y1 - y0) / 4:
                assert x0 < x < x1 and y0 < y < y1, (key, x, y)
    l0, t0, s0, _ = [A, B][[ax_a, ax_b].index(ax)]
    ins = tools.zoom(pg, ax, (x0, x1), (y0, y1), (l0 + at[0], t0 + s0 - at[1] - side, side, side), links=())
    parity(ins, data, lo, hi, ticks, fmt, xlim=(x0, x1), ylim=(y0, y1))
    return side / (s0 * (x1 - x0) / (hi - lo))


parity(ax_a, duty, 0, 1600, [0, 400, 800, 1200, 1600], fs.THOUSANDS)
ax_a.set_xlabel('Published reboiler duty (kW)'); ax_a.set_ylabel('Reproduced reboiler duty (kW)')
PUR = FuncFormatter(lambda v, p: f'{v:.1f}')                 # one decimal on every purity axis, insets included
parity(ax_b, pur, 99.3, 100.0, [99.4, 99.6, 99.8, 100.0], PUR)
ax_b.set_xlabel('Published product purity (mol%)'); ax_b.set_ylabel('Reproduced product purity (mol%)')
fs.ylab(ax_a, S, off_mm=11.5); fs.ylab(ax_b, S, off_mm=11.5)
mag_a = zoom(ax_a, ((790, 930), (790, 930)), duty, 0, 1600, (43.0, 7.0), 24.5, [800, 900], fs.THOUSANDS)
mag_b = zoom(ax_b, ((99.84, 99.92), (99.79, 99.87)), pur, 99.3, 100.0, (44.0, 14.0), 24.0, ([99.9], [99.8]), PUR)

keys = [Line2D([], [], ls='none', marker=mk, ms=ms, mfc=col, mec=K, mew=fs.LW_EDGE) for _, _, mk, ms, col in DESIGNS]
fs.legend(ax_a, keys, [d[1] for d in DESIGNS], loc='upper left', handletextpad=0.2, borderaxespad=0.1, labelspacing=0.35)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig1')
