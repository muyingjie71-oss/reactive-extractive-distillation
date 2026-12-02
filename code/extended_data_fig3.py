"""Extended Data Fig. 3: the amide must not react with the alcohol either.

a     ethanol lost in the extractive column against the selectivity of the catalyst stages, 1-3 mol% water
b     the same with twice and ten times the least amount of catalyst

Data (in data/): amide_side_reaction/ethanol_lost.csv, amide_side_reaction/measured_rate.csv,
    amide_side_reaction/more_catalyst.csv
Writes figures/extended_data_fig3.pdf, .svg and .png.
"""
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.patches import Rectangle
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 69.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
XL, XH, YL, YH = 10 ** 1.8, 10 ** 8.5, 10 ** -3.5, 1e2   # about half a decade past the data at each end, 10 mm per decade
                                                    # (XL puts the 100 tick 2 mm inside, so its label clears 100,000,000 of a)
DEC = 10.0
NX, NY = np.log10(XH / XL), np.log10(YH / YL)       # 6.7 and 5.5 decades
A = (16.0, 4.8, NX * DEC, NY * DEC); B = (A[0] + A[2] + 5.0, 4.8, NX * DEC, NY * DEC)   # shared y: 5 mm apart
BAND = '#DEEBF7'                                    # measured range of the amide's rate (light blue, no edge)
CIRCLE = dict(ls='none', marker='o', ms=4.2, mfc='white', mec=K, mew=0.8, zorder=7)
ALLOWED = 0.1                                       # % of the ethanol


def say(ax, x, y, s, ha='left', va='center_baseline', **kw):
    return ax.text(x, y, s, fontsize=fs.F_TICK, ha=ha, va=va, color=K, zorder=8, linespacing=1.05, **kw)


asp = rows('amide_side_reaction/ethanol_lost.csv')
mk = rows('amide_side_reaction/measured_rate.csv')
cat = rows('amide_side_reaction/more_catalyst.csv')
meas = [r for r in mk if r['marker'].startswith('measured rate')]
m_lo = min(float(r['selectivity']) for r in meas); m_hi = max(float(r['selectivity']) for r in meas)
need = {r['feed_water_mol_pct']: float(r['selectivity']) for r in mk if r['marker'].startswith('largest ratio')}
cen2 = [r for r in meas if r['feed_water_mol_pct'] == '2' and 'central' in r['marker']][0]

ax_a, ax_b = pg.axis(*A), pg.axis(*B)
pg.letter('a', 0.3, 1.0); pg.letter('b', B[0] - 3.5, 1.0)
for ax in (ax_a, ax_b):
    tools.decade_axis(ax, 'x', XL, XH, labelled=(1e2, 1e4, 1e6, 1e8)); tools.decade_axis(ax, 'y', YL, YH)
    ax.add_patch(Rectangle((m_lo, YL), m_hi - m_lo, YH - YL, fc=BAND, ec='none', zorder=1))
    ax.plot([XL, XH], [ALLOWED, ALLOWED], zorder=2, **fs.REF)
    ax.set_xlabel('Selectivity (nitrile with water over amide with ethanol)')
say(ax_a, XL * 1.4, ALLOWED * 1.35, 'Allowed')
TOPLAB = 50.0                                       # height of the labels at the top of a and b (% of the ethanol), one line
say(ax_a, (m_lo * m_hi) ** 0.5, TOPLAB, 'Measured', ha='center')

# a: feeds with 1, 2 and 3 mol% water
for w, c_, lw in (('1', fs.BLUES[1], tools.LW_LINE4), ('3', fs.BLUES[1], tools.LW_LINE4), ('2', fs.BLUES[2], tools.LW_LINE4)):
    rr = sorted([r for r in asp if r['feed_water_mol_pct'] == w], key=lambda r: float(r['selectivity_at_catalyst_T']))
    xs_, ys_ = [float(r['selectivity_at_catalyst_T']) for r in rr], [float(r['ethanol_lost_pct']) for r in rr]
    assert XL < min(xs_) and max(xs_) < XH and YL < min(ys_) and max(ys_) < YH       # every point inside the frame
    ax_a.plot(xs_, ys_, color=c_, lw=lw, zorder=4)
s_need = need['2']
ax_a.plot([s_need], [ALLOWED], **CIRCLE)
say(ax_a, s_need / 1.25, ALLOWED / 1.6, 'About 1 million\nneeded', ha='right', va='top')
ax_a.plot([float(cen2['selectivity'])], [float(cen2['ethanol_lost_pct'])], ls='none', marker='o', ms=4.2, mfc=fs.BLUES[2], mec=K,
          mew=fs.LW_EDGE, zorder=7)
say(ax_a, 330, TOPLAB, '1–3 mol% water', ha='left')
ax_a.set_ylabel('Ethanol lost (%)')

# b: twice and ten times the least catalyst
for case, c_, lw, lab, (lx, ly, ha) in (     # labels inside the frame: below the lower curve, above the upper one as in a
        ('catalyst 2x minimum, stages 28-31', fs.BLUES[1], tools.LW_LINE4, 'Twice the catalyst', (6.0e4, 0.85, 'right')),
        ('catalyst 10x minimum, stages 28-40', fs.BLUES[2], tools.LW_LINE4, 'Ten times the catalyst', (330, TOPLAB, 'left'))):
    rr = sorted([r for r in cat if r['case'] == case], key=lambda r: float(r['selectivity_at_catalyst_T']))
    xs = np.array([float(r['selectivity_at_catalyst_T']) for r in rr]); ys = np.array([float(r['ethanol_lost_pct']) for r in rr])
    ax_b.plot(xs, ys, color=c_, lw=lw, zorder=4)
    assert XL < xs.min() and xs.max() < XH and YL < ys.min() and ys.max() < YH       # every point inside the frame
    say(ax_b, lx, ly, lab, ha=ha)
    at = float(np.exp(np.interp(np.log(float(cen2['selectivity'])), np.log(xs), np.log(ys))))
ax_b.tick_params(labelleft=False)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig3')
