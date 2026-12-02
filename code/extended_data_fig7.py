"""Extended Data Fig. 7: heat of the two processes.

a     heat without heat integration by task
b     heat of the whole ethanol/THF process after heat integration

Data (in data/): costs/heat_after_integration.csv, costs/heat_by_job_acetone_methanol.csv,
    costs/heat_by_job_ethanol_thf.csv, regeneration_heat/break_even_windows.csv
Writes figures/extended_data_fig7.pdf, .svg and .png.
"""
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 65.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
T1, HH = 9.5, 44.0
A = (14.5, T1, 92.0, HH); B = (122.0, T1, 50.0, HH)
JOBS = (('First column', 'Extractive column'), ('Alcohol column', 'Alcohol column'), ('Water removal', 'Water removal'))
CIRCLE = dict(ls='none', marker='o', ms=4.2, mfc='white', mec=K, mew=0.8, zorder=7)


def say(ax, x, y, s, ha='left', va='center_baseline', **kw):
    return ax.text(x, y, s, fontsize=fs.F_TICK, ha=ha, va=va, color=K, zorder=8, linespacing=1.05, **kw)


c1 = rows('costs/heat_by_job_ethanol_thf.csv')
c2 = [r for r in rows('costs/heat_by_job_acetone_methanol.csv') if r['property_set'] == 'Do2016']
ZS = [1, 2, 3, 5, 10, 20, 34]
heat = {(int(float(r['feed_water_mol_pct'])), r['job']): (float(r['DMSO_kW']), float(r['RED_kW'])) for r in c1}
for z in ZS:                                         # the parts add up to the totals of the file
    tot = heat[(z, 'Total')]
    assert all(abs(sum(heat[(z, j)][k] for j, _ in JOBS) - tot[k]) < 0.6 for k in (0, 1)), z
am = {r['flowsheet']: (float(r['first_column_kW']), float(r['alcohol_column_kW']), float(r['water_removal_kW'])) for r in c2}

ax_a, ax_b = pg.axis(*A), pg.axis(*B)
pg.letter('a', 0.3, 1.0); pg.letter('b', B[0] - 11.0, 1.0)

# a: by task, no integration
BW, GAP = 0.36, 0.04                                 # bar width and the gap inside a pair, in group units
HALF = BW + GAP / 2                                  # half the width of a pair of bars
XL0, BREAK = -0.6, 3.0                               # left end of the axis (group units), break between the two rules (mm)
# The name Acetone/methanol (7 pt) is wider than its pair of bars. Its rule is as wide as the name and ends flush with the
_t = pg.head(0.0, 0.0, 'Acetone/methanol'); pg.fig.canvas.draw()
NAME_W = _t.get_window_extent(pg.fig.canvas.get_renderer()).width * 25.4 / pg.fig.dpi; _t.remove()
U = (A[2] - NAME_W - BREAK) / (len(ZS) - 1 + HALF - XL0)            # mm per group unit
X = list(range(len(ZS))) + [XL0 + (A[2] - NAME_W / 2) / U]           # acetone/methanol set apart
XR = XL0 + A[2] / U
for x, parts in [(X[i], [heat[(z, j)] for j, _ in JOBS]) for i, z in enumerate(ZS)] + [(X[-1], list(zip(am['DMSO'], am['RED'])))]:
    for k, cols, dx in ((0, fs.REDS, -(BW + GAP) / 2), (1, fs.BLUES, (BW + GAP) / 2)):
        b0 = 0.0
        for (v, c_) in zip([p[k] for p in parts], cols):
            ax_a.add_patch(Rectangle((x + dx - BW / 2, b0), BW, v, fc=c_, ec=K, lw=fs.LW_EDGE, zorder=3)); b0 += v
ax_a.set_xlim(XL0, XR); ax_a.set_ylim(0, 6500); ax_a.set_clip_on(False)
ax_a.xaxis.set_major_locator(FixedLocator(X)); ax_a.set_xticklabels([str(z) for z in ZS] + ['2'])
tools.no_tick_marks(ax_a, 'x')
ax_a.yaxis.set_major_locator(FixedLocator([0, 2000, 4000, 6000]))
ax_a.yaxis.set_major_formatter(fs.THOUSANDS)
ax_a.set_ylabel('Heat without heat recovery (kW)')         # plain words for heat integration (caption: minimum temperature difference 10 K)
ax_a.set_xlabel('Water in feed (mol%)')
XLO, XHI = ax_a.get_xlim()
to_mm = lambda x: A[0] + (x - XLO) / (XHI - XLO) * A[2]
for x0_, x1_, name in ((XL0, X[len(ZS) - 1] + HALF, 'Ethanol/THF'), (XR - NAME_W / U, XR, 'Acetone/methanol')):
    pg.head((to_mm(x0_) + to_mm(x1_)) / 2, T1 - 3.2, name)  # the mixture over its bars, the rules end at the frame
    pg.fig.add_artist(matplotlib.lines.Line2D([to_mm(x0_) / W, to_mm(x1_) / W], [1 - (T1 - 2.0) / H] * 2, color=K, lw=fs.LW_EDGE))
# key: one pair of swatches per task
KX, KY, KS = -0.35, 5350, 380
for i, (j, name) in enumerate(reversed(JOBS)):
    y = KY - i * KS * 1.45
    for k, cols in enumerate((fs.REDS, fs.BLUES)):
        ax_a.add_patch(Rectangle((KX + k * 0.32, y - KS / 2), 0.28, KS, fc=cols[2 - i], ec=K, lw=fs.LW_EDGE, zorder=5))
    say(ax_a, KX + 0.75, y, name)
say(ax_a, KX, KY + KS * 1.2, 'DMSO process left, RED right', va='bottom')

# b: after integration of the whole process
hi = rows('costs/heat_after_integration.csv')
z = np.array([float(r['feed_water_mol_pct']) for r in hi])
series = (('DMSO_kW_dTmin10', fs.RED, 'o', False, '-', 'DMSO process'), ('RED_kW_dTmin10', fs.BLUE, 's', False, '-', 'RED'),
          ('RED_ideal_regeneration_kW_dTmin10', fs.BLUE, 's', True, (0, (3, 2)), 'RED, reaction heat only'))
ys = {}
for col, c_, m, op, ls, lab in series:
    y = np.array([float(r[col]) for r in hi]); ys[col] = y
    ax_b.plot(z, y, color=c_, lw=tools.LW_LINE4, ls=ls, zorder=4)
    ax_b.plot(z, y, ls='none', marker=m, ms=4.2 if m == 'o' else 3.9, mfc='white' if op else c_, mec=c_ if op else K,
              mew=0.8 if op else fs.LW_EDGE, zorder=5)
win = {r['scavenger']: r for r in tools.rows(DATA, 'regeneration_heat/break_even_windows.csv')}
z_des = float(win['2-cyanopyridine, as designed']['whole_flowsheet_after_heat_integration_ethanol_THF_pct'])
z_rx = float(win['2-cyanopyridine, reaction heat only']['whole_flowsheet_after_heat_integration_ethanol_THF_pct'])
YB = (1900.0, 5000.0)                                # 1,900, not 2,000: room under the lowest line for the two crossing values
KW_MM = (YB[1] - YB[0]) / HH                         # kW per mm on b
DEC_MM = B[2] / np.log10(100.0 / 0.8)                # mm per decade on b
xmm = lambda x, mm: x * 10 ** (mm / DEC_MM)          # x moved by mm along the log axis
# the crossing values at the foot of their dotted lines, 6.0 on the left and 22.7 on the right of its line, so that no
for zc, col, ha in ((z_des, 'RED_kW_dTmin10', 'right'), (z_rx, 'RED_ideal_regeneration_kW_dTmin10', 'left')):
    yc = float(np.interp(np.log(zc), np.log(z), ys['DMSO_kW_dTmin10']))
    yr = float(np.interp(np.log(zc), np.log(z), ys[col]))
    assert abs(yc - yr) / yc < 0.03, (zc, yc, yr)                 # the lines do cross there
    ax_b.plot([zc], [yc], **CIRCLE)
    ax_b.plot([zc, zc], [YB[0], yc], zorder=2, **fs.REF)
    say(ax_b, xmm(zc, -0.8 if ha == 'right' else 0.8), YB[0] + 0.9 * KW_MM, f'{zc:.1f} mol%', ha=ha, va='baseline')
tools.decade_axis(ax_b, 'x', 0.8, 100.0)
ax_b.set_ylim(*YB); ax_b.yaxis.set_major_locator(FixedLocator([2000, 3000, 4000, 5000]))
ax_b.yaxis.set_major_formatter(fs.THOUSANDS)
ax_b.set_ylabel('Heat with heat recovery (kW)'); ax_b.set_xlabel('Water in feed (mol%)')
say(ax_b, 38, ys['RED_kW_dTmin10'][-1], 'RED')
say(ax_b, xmm(0.8, 1.2), max(ys['DMSO_kW_dTmin10'][:3]) + 1.6 * KW_MM, 'DMSO process', va='baseline')
say(ax_b, xmm(100.0, -1.0), ys['RED_ideal_regeneration_kW_dTmin10'][-1] + 1.3 * KW_MM, 'RED, reaction\nheat only',
    ha='right', va='bottom', multialignment='left')

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig7')
