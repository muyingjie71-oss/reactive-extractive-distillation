"""Supplementary Fig. 1: changes of operation do not restore the published designs.

a, b  purity of the alcohol product of the ethanol/THF (a) and acetonitrile/isopropanol (b) designs

Data (in data/): published_designs/operation_changes.csv
Writes figures/supplementary_fig1.pdf, .svg and .png.
"""
from pathlib import Path
import matplotlib
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 56.5
pg = fs.Page(W, H)
S1, S10 = fs.ORANGE, fs.mix(fs.ORANGE, .62)
HEAD = {'ethanol/THF': 'Ethanol/THF', 'acetonitrile/isopropanol': 'Acetonitrile/isopropanol'}


STEPS = (('0', 'Published operation'), ('1', 'Alcohol distillate adjusted'), ('2', 'Also EO feed × 1.1'),
         ('3', 'Also EO feed × 1.2'), ('4', 'Also reflux × 1.5'), ('5', 'Also reflux × 2'))

rows = tools.rows(DATA, 'published_designs/operation_changes.csv')
designs = ('ethanol/THF', 'acetonitrile/isopropanol')
SPEC = {d: float(next(r for r in rows if r['design'] == d and r['operating_change'] == 'as printed in the paper')['alcohol_product_purity_pct'])
        for d in designs}
assert SPEC == {'ethanol/THF': 99.5, 'acetonitrile/isopropanol': 99.9}, SPEC
data = {}
for d in designs:
    rs = [r for r in rows if r['design'] == d and r['converged'] == 'True' and r['selectivity'] not in ('', 'inf')]
    steps = []
    for code, label in STEPS:
        v = {float(r['selectivity']): float(r['alcohol_product_purity_pct']) for r in rs if r['operating_change'].startswith(code + ' ')}
        assert set(v) == {10.0, 1.0}, (d, code, v)
        steps.append((label, v[10.0], v[1.0]))
    stage = sorted((int(float(r['EO_feed_stage'])), float(r['alcohol_product_purity_pct'])) for r in rs
                   if r['operating_change'].startswith('EO fed on stage'))
    pub = {int(r['published_EO_stage']) for r in rs}
    assert len(stage) == 4 and len(pub) == 1 and all(float(r['selectivity']) == 1.0 for r in rs if r['operating_change'].startswith('EO fed'))
    pub = pub.pop()
    steps += [(f'EO fed {abs(s - pub)} stages {"higher" if s < pub else "lower"}', None, v) for s, v in stage]
    data[d] = steps
    best = max(max(x for x in (a, b) if x is not None) for _, a, b in steps)

N, N6 = len(data[designs[0]]), len(STEPS)          # the cumulative changes, then the feed-stage moves (S = 1 only)
GAP, HR = 0.6, 1.1
ROW, TOP, LAB = 3.5, 4.8, 27.5                      # row pitch, top of the axes (3.8 mm below the letters), width of the row labels (mm)
XMAX = 105.0
AW = (W - 1.5 - 6.0) / 2 - LAB - 1.0               # axis width (mm), right edge at 178.5 mm
X0 = (LAB + 1.0, LAB + 1.0 + AW + 6.0 + LAB + 1.0)  # left edges of the two axes
YS = [j if j < N6 else j + GAP for j in range(N)]
AH = (YS[-1] + 1.1 + HR) * ROW                     # 0.6 row below the last bar: it clears the inward ticks by 0.55 mm
BH = 0.36                                           # bar height in rows
for i, d in enumerate(designs):
    ax = pg.axis(X0[i], TOP, AW, AH)
    for y, (label, at10, at1) in zip(YS, data[d]):
        if at10 is not None:
            ax.barh(y - BH / 2, at10, height=BH, color=S10, edgecolor=K, linewidth=fs.LW_EDGE, zorder=3)
            ax.barh(y + BH / 2, at1, height=BH, color=S1, edgecolor=K, linewidth=fs.LW_EDGE, zorder=3)
        else:
            ax.barh(y, at1, height=BH, color=S1, edgecolor=K, linewidth=fs.LW_EDGE, zorder=3)
    ax.axvline(SPEC[d], **dict(fs.REF, zorder=2))
    ax.set_xlim(0, XMAX); ax.set_ylim(YS[-1] + 0.6, -0.5 - HR)
    ax.xaxis.set_major_locator(FixedLocator([0, 20, 40, 60, 80, 100]))
    ax.set_yticks(YS); ax.set_yticklabels([s[0] for s in data[d]])
    tools.no_tick_marks(ax, 'y')
    ax.set_xlabel('Alcohol product purity (mol%)')
    pg.letter('ab'[i], X0[i] - LAB - 0.7, 1.0)
    ax.text(1.5 / AW * XMAX, -0.5 - HR + 1.05 / ROW, HEAD[d], ha='left', va='top', fontsize=fs.F_TICK)
    pg.text(X0[i] + AW * SPEC[d] / XMAX, TOP - 0.5, f'Specification {SPEC[d]:g}', ha='right', va='bottom')
    if i == 0:                                       # key in the free corner of a, right of the feed-stage bars
        for n, (col, s) in enumerate(((S10, 'Selectivity 10'), (S1, 'Selectivity 1'))):
            y = YS[N6] + 0.5 + n * 1.0
            ax.add_patch(Rectangle((62.0, y - 0.22), 5.0, 0.44, fc=col, ec=K, lw=fs.LW_EDGE, zorder=3))
            ax.text(69.5, y, s, va='center', ha='left', fontsize=fs.F_TICK)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'supplementary_fig1')
