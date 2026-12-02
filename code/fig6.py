"""Fig. 6: limits for any reagent.

a     heat per mole of water removed, from the design with 2-cyanopyridine down to the minimum
b, c  feeds in which each reagent would need less heat than the recovery column, ethanol/THF (b), acetone/methanol (c)

Data (in data/): published_designs/feed_water_published.csv, regeneration_heat/break_even_windows.csv,
    regeneration_heat/minimum_heat_and_break_even.csv, regeneration_heat/recovery_column_at_published_feeds.csv,
    regeneration_heat/recovery_column_fit.csv, regeneration_heat/recovery_column_heat.csv,
    regeneration_heat/reference_lines.csv
Writes figures/fig6.pdf, .svg and .png.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
import matplotlib.lines
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 43.2
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
PADR = 0.6                                          # frame beyond the outer rows, in rows: the inward ticks stay 1.2 mm clear of the bars
T1, HH = 8.5, (3 + 2 * PADR) * 6.0                  # top and height of the axes, mm (four rows, 6 mm apart)
A = (33.5, T1, 70.0, HH); B = (110.5, T1, 30.0, HH); C = (147.5, T1, 30.0, HH)   # equal gaps (7 mm), b and c equal
YR = (0, 1, 2, 3)                                   # rows, top to bottom
BH = 0.5                                            # bar height in rows (3 mm)
PUR = fs.PURPLES[2]                                 # minimum heat of any reagent
STEAM = 8.0 / 1000.0                                # US$ per kmol of water for 1 kJ per mole (8 US$/GJ)
ROW_NAMES = ('2-Cyanopyridine, as designed', 'Minimum for any reagent,\nregenerated at 310 °C', 'Minimum for any reagent,\nregenerated at 150 °C',
             'Published feeds')
T_XLAB = T1 + HH + 7.2                              # baseline of the x labels, mm


def say(ax, x, y, s, ha='left', va='center_baseline', color=K, **kw):
    return ax.text(x, y, s, fontsize=fs.F_TICK, ha=ha, va=va, color=color, zorder=8, linespacing=1.05, **kw)


def bar(ax, y, x0, x1, fc, ls='-', z=3):
    ax.add_patch(Rectangle((x0, y - BH / 2), x1 - x0, BH, fc=fc, ec=K, lw=fs.LW_EDGE, ls=ls, zorder=z))


# data
win = {r['scavenger']: r for r in rows('regeneration_heat/break_even_windows.csv')}
HOT, COLD, CN = 'thermodynamic minimum, regenerator 310 C', 'thermodynamic minimum, regenerator 150 C', '2-cyanopyridine, as designed'
ref = {r['line']: r for r in rows('regeneration_heat/reference_lines.csv')}
note = ref['2-cyanopyridine, regeneration as designed']['note']
q_vap = float(re.search(r'vaporize (\d+)', note).group(1)); q_rx = float(re.search(r'reaction (\d+)', note).group(1))
q_cn = float(win[CN]['q_ethanol_THF_kJ_per_mol'])
assert q_cn == float(ref['2-cyanopyridine, regeneration as designed']['kJ_per_mol_from']) == float(win[CN]['q_acetone_methanol_kJ_per_mol'])
assert q_rx == float(ref['2-cyanopyridine, reaction heat only']['kJ_per_mol_from'])
q_sep = q_cn - q_rx - q_vap                         # the columns and the decanter that part the nitrile from the water
q310, q150 = float(win[HOT]['q_ethanol_THF_kJ_per_mol']), float(win[COLD]['q_ethanol_THF_kJ_per_mol'])
pub = {round(float(r['feed_water_mol_pct'])): float(r['recovery_column_ethanol_THF_kJ_per_mol']) for r in rows('regeneration_heat/recovery_column_at_published_feeds.csv')}
q30, q40 = pub[30], pub[40]
pf = rows('published_designs/feed_water_published.csv')
f0 = min(float(r['feed_water_from_mol_pct']) for r in pf); f1 = max(float(r['feed_water_to_mol_pct']) for r in pf)
fitp = {r['mixture']: r for r in rows('regeneration_heat/recovery_column_fit.csv')}
rc = rows('regeneration_heat/recovery_column_heat.csv')
two = rows('regeneration_heat/minimum_heat_and_break_even.csv')


def meet(mix, q):
    """water content (mol%) where the recovery column (fitted line) needs q kJ per mole of water"""
    a_kw, b_kw = float(fitp[mix]['fixed_heat_a_kW']), float(fitp[mix]['slope_kW_per_mol_pct'])
    return a_kw / (q * tools.F_MOL_S / 100.0 - b_kw)


def simulated(mix):
    pts = [float(r['feed_water_mol_pct']) for r in rc if r['mixture'] == mix and r['kind'] == 'point']
    return min(pts), max(pts)


for r in two:                                       # the two files agree on the minimum heat
    if r['regenerator_T_C'] in ('150', '310'):
        key = HOT if r['regenerator_T_C'] == '310' else COLD
        qk = 'q_ethanol_THF_kJ_per_mol' if r['mixture'] == 'ethanol/THF' else 'q_acetone_methanol_kJ_per_mol'
        assert abs(float(r['tier2_single_effect_kJ']) - float(win[key][qk])) < 0.15, r

ax_a, ax_b, ax_c = pg.axis(*A), pg.axis(*B), pg.axis(*C)
pg.letter('a', 0.3, 1.0); pg.letter('b', B[0] - 3.5, 1.0); pg.letter('c', C[0] - 3.5, 1.0)
for x0_, x1_, name in ((A[0], B[0] + B[2], 'Ethanol/THF'), (C[0], C[0] + C[2], 'Acetone/methanol')):   # the mixture over its panels
    pg.head((x0_ + x1_) / 2, 5.4, name)
    pg.fig.add_artist(matplotlib.lines.Line2D([(x0_ + 1.0) / W, (x1_ - 1.0) / W], [1 - 6.6 / H] * 2, color=K,
                                              lw=fs.LW_EDGE))   # 1 mm short of the frame corners, so it reads as the head's rule


# a: heat per mole of water, from the design down to the minimum
y = YR[0]
x0 = 0.0
for v, c_, lab, tc in ((q_rx, fs.BLUES[1], 'Reaction', K), (q_vap, '#9ECAE1', 'Vaporizing', K), (q_sep, fs.BLUES[0], 'Separation', K)):
    bar(ax_a, y, x0, x0 + v, c_)
    say(ax_a, x0 + v / 2, y, lab, ha='center', color=tc)
    x0 += v
say(ax_a, q_cn + 6, y, f'{q_cn:.0f}')
for y, q in ((YR[1], q310), (YR[2], q150)):
    bar(ax_a, y, 0, q, PUR)
    say(ax_a, q + 6, y, f'{q:.0f}')
y = YR[3]
bar(ax_a, y, 0, q40, fs.RED); bar(ax_a, y, q40, q30, fs.REDS[0])
say(ax_a, q30 + 6, y, f'{q40:.0f}–{q30:.0f}, recovery column')
ax_a.plot([q310, q310], [YR[0] - PADR, YR[-1] + PADR], zorder=1, **fs.REF)   # the minimum at 310 C, behind the bars
ax_a.set_xlim(0, 500); ax_a.xaxis.set_major_locator(FixedLocator([0, 100, 200, 300, 400, 500]))
pg.text(A[0] + A[2] / 2, T_XLAB, 'Heat per mole of water (kJ)', ha='center', va='baseline', fontsize=fs.F_LAB)
ax_a.set_ylim(YR[-1] + PADR, YR[0] - PADR)
ax_a.yaxis.set_major_locator(FixedLocator(YR)); ax_a.set_yticklabels(ROW_NAMES, fontsize=fs.F_TICK, linespacing=1.05)
tools.no_tick_marks(ax_a, 'y')


# b, c: feeds in which each would need less heat than the recovery column
for ax, mix, qk, wk in ((ax_b, 'ethanol/THF', 'q_ethanol_THF_kJ_per_mol', 'largest_feed_water_ethanol_THF_pct'),
                        (ax_c, 'acetone/methanol', 'q_acetone_methanol_kJ_per_mol', 'largest_feed_water_acetone_methanol_pct')):
    tools.decade_axis(ax, 'x', 1.0, 100.0)
    zlo, zhi = simulated(mix)
    mm_per_dec = (B[2] if ax is ax_b else C[2]) / 2.0
    ends = []
    for y, key, c_ in ((YR[0], CN, fs.BLUES[2]), (YR[1], HOT, PUR), (YR[2], COLD, PUR)):
        z = float(win[key][wk])
        assert abs(meet(mix, float(win[key][qk])) - z) < 0.12, (mix, key, meet(mix, float(win[key][qk])), z)   # file rounded to 0.1
        if z > zhi and np.log10(z / zhi) * mm_per_dec > 1.0:      # beyond the simulated feeds: extrapolated
            bar(ax, y, 1.0, zhi, c_); bar(ax, y, zhi, z, tools.LEAST if c_ == PUR else fs.BLUES[0], ls=(0, (2, 1.2)))
        else:
            bar(ax, y, 1.0, z, c_)
        say(ax, z * 1.15, y, f'{z:.1f}')
        ends.append(z)
    bar(ax, YR[3], f0, f1, fs.ORANGE)
    say(ax, (f0 * f1) ** 0.5, YR[3], f'{f0:.0f}–{f1:.0f}', ha='center')
    ax.set_ylim(YR[-1] + PADR, YR[0] - PADR)
    ax.tick_params(axis='y', left=False, labelleft=False)
pg.text((B[0] + C[0] + C[2]) / 2, T_XLAB, 'Water in feed (mol%)', ha='center', va='baseline', fontsize=fs.F_LAB)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'fig6')
