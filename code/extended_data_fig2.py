"""Extended Data Fig. 2: what could move the break-even.

a     total annual cost of RED over that of the DMSO process with 1-3 mol% water, with the sensitivity cases
b     total annual cost of the acetone/methanol designs against the water in the feed

Data (in data/): costs/tac_acetone_methanol.csv, costs/tac_ethanol_thf.csv, costs/tac_sensitivity.csv
Writes figures/extended_data_fig2.pdf, .svg and .png.
"""
from pathlib import Path
import matplotlib
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 57.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
T1, HH = 4.8, 42.0
A = (15.0, T1, 71.0, HH); B = (W - 1.5 - 71.0, T1, 71.0, HH)
BOXH = 0.75 / (71.0 / 3.0)
WATER_ED = fs.GREY


def say(ax, x, y, s, ha='left', va='center_baseline', **kw):
    return ax.text(x, y, s, fontsize=fs.F_TICK, ha=ha, va=va, color=K, zorder=8, linespacing=1.05, **kw)


rob = rows('costs/tac_sensitivity.csv')
c1 = {float(r['feed_water_mol_pct']): r for r in rows('costs/tac_ethanol_thf.csv')}
c2 = {float(r['feed_water_mol_pct']): r for r in rows('costs/tac_acetone_methanol.csv')}


def rng(mix, z):
    r = [x for x in rob if x['mixture'] == mix and x['case'].startswith('sensitivity') and float(x['feed_water_mol_pct']) == z]
    return tuple(float(v) for v in r[0]['range'].split('-')) if r else None


def liq(mix, z):
    r = [x for x in rob if x['mixture'] == mix and x['case'].startswith('hypothetical liquid amide') and float(x['feed_water_mol_pct']) == z]
    return float(r[0]['to_DMSO']) if r else None


ax_a, ax_b = pg.axis(*A), pg.axis(*B)
pg.letter('a', 0.3, 1.0); pg.letter('b', B[0] - 13.5, 1.0)

# a: RED over the DMSO process at 1-3 mol% water
ZS = (1.0, 2.0, 3.0)
OFF = {'ethanol/THF': -0.13, 'acetone/methanol': 0.13}
MK = {'ethanol/THF': 'o', 'acetone/methanol': 's'}
MS = {'o': 4.2, 's': 3.9, '^': 4.6}                  # the sizes of the other figures
base = {'ethanol/THF': {z: float(c1[z]['RED_to_DMSO']) for z in ZS}, 'acetone/methanol': {z: float(c2[z]['RED_to_DMSO']) for z in ZS}}
assert rng('ethanol/THF', 1.0) == (float(c1[1.0]['sensitivity_low']), float(c1[1.0]['sensitivity_high']))
ax_a.plot([-0.5, 2.5], [1.0, 1.0], zorder=1, **fs.REF)
for mix in ('ethanol/THF', 'acetone/methanol'):
    for i, z in enumerate(ZS):
        x = i + OFF[mix]
        r = rng(mix, z)
        if r:
            ax_a.add_patch(Rectangle((x - BOXH, r[0]), 2 * BOXH, r[1] - r[0], fc=fs.BLUES[0], ec=K, lw=fs.LW_EDGE, zorder=3))
        ax_a.plot([x], [base[mix][z]], ls='none', marker=MK[mix], ms=MS[MK[mix]], mfc=fs.BLUE, mec=K, mew=fs.LW_EDGE, zorder=5)
        l_ = liq(mix, z)
        if l_:
            ax_a.plot([x], [l_], ls='none', marker=MK[mix], ms=MS[MK[mix]], mfc='white', mec=fs.BLUE, mew=0.8, zorder=5)
say(ax_a, 2.45, 0.995, 'Equal cost', ha='right', va='top')
keys = [ax_a.plot([], [], ls='none', marker='o', ms=MS['o'], mfc=fs.BLUE, mec=K, mew=fs.LW_EDGE)[0],
        ax_a.plot([], [], ls='none', marker='s', ms=MS['s'], mfc=fs.BLUE, mec=K, mew=fs.LW_EDGE)[0],
        tuple(ax_a.plot([], [], ls='none', marker=m, ms=MS[m], mfc='white', mec=fs.BLUE, mew=0.8)[0] for m in ('o', 's'))]
ax_a.legend(keys, ['Ethanol/THF', 'Acetone/methanol', 'Liquid amide'], loc='upper left',
            handler_map={tuple: HandlerTuple(ndivide=None)}, **fs.LEG)
ax_a.set_xlim(-0.5, 2.5); ax_a.xaxis.set_major_locator(FixedLocator([0, 1, 2])); ax_a.set_xticklabels(['1', '2', '3'])
tools.no_tick_marks(ax_a, 'x')
ax_a.set_ylim(0.94, 1.24); ax_a.yaxis.set_major_locator(FixedLocator([0.95, 1.0, 1.05, 1.1, 1.15, 1.2]))
ax_a.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f'{v:.2f}'))
ax_a.set_xlabel('Water in feed (mol%)'); ax_a.set_ylabel('Total annual cost of RED\nrelative to the DMSO process')

# b: acetone/methanol, three processes
ws = sorted(float(x['feed_water_mol_pct']) for x in rob if x['mixture'] == 'acetone/methanol' and x['case'] == 'water as entrainer')
wtac = {float(x['feed_water_mol_pct']): float(x['kUSD_per_yr']) for x in rob if x['mixture'] == 'acetone/methanol' and x['case'] == 'water as entrainer'}
zd = sorted(c2); zr = [z for z in zd if c2[z]['RED_kUSD_per_yr']]
lines = ((zd, [float(c2[z]['DMSO_kUSD_per_yr']) for z in zd], fs.RED, 'o', 6),  # DMSO circles over the RED squares
         (zr, [float(c2[z]['RED_kUSD_per_yr']) for z in zr], fs.BLUE, 's', 5),
         (ws, [wtac[z] for z in ws], WATER_ED, '^', 5))
tools.water_axis(ax_b, lo=0.8, hi=13, ticks=(1, 2, 3, 5, 10))
for xs, ys, c_, m, zm in lines:
    ax_b.plot(xs, ys, color=c_, lw=tools.LW_LINE4, zorder=4)
    ax_b.plot(xs, ys, ls='none', marker=m, ms=MS[m], mfc=c_, mec=K, mew=fs.LW_EDGE, zorder=zm)
say(ax_b, 12.0, wtac[5.0] + 18, 'Water as entrainer', ha='right', va='bottom')
say(ax_b, (5.0 * 10.0) ** 0.5, float(c2[5.0]['DMSO_kUSD_per_yr']) + 14, 'DMSO process', ha='center', va='bottom')  # above its line
say(ax_b, zr[-1] * 1.08, float(c2[zr[-1]]['RED_kUSD_per_yr']), 'RED')
ax_b.set_ylim(800, 1400); ax_b.yaxis.set_major_locator(FixedLocator([800, 1000, 1200, 1400]))
ax_b.yaxis.set_major_formatter(fs.THOUSANDS)
ax_b.set_ylabel('Total annual cost\n(thousand US$ per year)')
say(ax_b, 0.85, 1385, 'Acetone/methanol', va='top')

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig2')
