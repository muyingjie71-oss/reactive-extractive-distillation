"""Extended Data Fig. 6: minimum heat of regeneration.

a     against the regeneration temperature, for ethanol/THF and acetone/methanol
b     against the water left in the dried alcohol, ethanol/THF

Data (in data/): regeneration_heat/minimum_heat_derivation.csv, regeneration_heat/minimum_heat_vs_temperature.csv
Writes figures/extended_data_fig6.pdf, .svg and .png.
"""
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.ticker import FixedLocator
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 66.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
T1M, HH = 11.0, 44.0
A = (15.5, T1M, 88.0, HH); B = (108.5, T1M, 60.0, HH)
R = 8.314462618e-3                                   # kJ per mol and K
K0 = 273.15
A_USED = 0.002                                       # water activity in the column at 0.1 mol% water, activity coefficient 2
GAMMA = A_USED / 0.001
COL = {'ethanol/THF': fs.PURPLES[2], 'acetone/methanol': fs.PURPLES[1]}
NAME = {'ethanol/THF': 'Ethanol/THF', 'acetone/methanol': 'Acetone/methanol'}
LS = {'1 atm': '-', '0.1 bar': (0, (3.2, 1.6))}
LW = fs.LW_FIT
MK = {'ethanol/THF': dict(marker='o', ms=4.2), 'acetone/methanol': dict(marker='s', ms=3.9)}
ZP = {'ethanol/THF': 6.5, 'acetone/methanol': 6.0}
HLEN = 2.6                                           # key handle length (font sizes)


def key_dash(lw=LW, on=3.2, off=1.6):
    """dash offset that centres a dash under the marker of a key handle, so the handle is symmetric around its marker"""
    L, d, P = HLEN * fs.F_LEG, on * lw, (on + off) * lw
    return (((d / 2 - L / 2) % P) / lw, (on, off))
HOLD_LINE = dict(color=K, lw=fs.LW_FIT, zorder=3)                 # model line, 0.8 pt as the curves


def say(ax, x, y, s, ha='left', va='center_baseline', **kw):
    return ax.text(x, y, s, fontsize=fs.F_TICK, ha=ha, va=va, color=K, zorder=8, linespacing=1.05, **kw)


# the two bounds, from the data
bd = rows('regeneration_heat/minimum_heat_derivation.csv')
SRC = {'low-pressure steam 160 C': 150.0, 'medium-pressure steam 184 C': 174.0, 'high-pressure steam 254 C': 244.0, 'fired heater': 310.0}
mix = {}
for m in COL:
    rr = [r for r in bd if r['mixture'] == m]
    t1 = float(rr[0]['T1_K'])
    hold = {float(r['condition'].split('a_w = ')[1].split(',')[0]): float(r['kJ_per_mol_water'])
            for r in rr if r['requirement'].startswith('hold')}
    rel = {}
    for r in rr:
        if r['requirement'].startswith('release'):
            src = next(s for s in SRC if r['condition'].startswith(s))
            p = '0.1 bar' if r['condition'].endswith('0.1 bar') else '1 atm'
            assert abs(float(r['T2_K']) - K0 - SRC[src]) < 1e-6
            rel[(p, SRC[src])] = float(r['kJ_per_mol_water'])
    w = {p: rel[(p, 150.0)] * (1 - t1 / (150.0 + K0)) for p in LS}          # minimum work of lifting the water, kJ per mol
    mix[m] = dict(T1=t1, hold=hold[A_USED], hold_rows=hold, rel=rel, W=w)
    for (p, t2), q in rel.items():                                          # the curve passes through every row
        assert abs(w[p] / (1 - t1 / (t2 + K0)) - q) < 0.1, (m, p, t2)
    for a_w, q in hold.items():                                             # 0.005, 0.002 (used) and 0.0002
        assert abs(hold[A_USED] + R * t1 * np.log(A_USED / a_w) - q) < 0.1, (m, a_w)


def release(m, t2_c, p, a_w=A_USED):
    d = mix[m]
    return (d['W'][p] + R * d['T1'] * np.log(A_USED / a_w)) / (1 - d['T1'] / (t2_c + K0))


def hold(m, a_w=A_USED):
    return mix[m]['hold'] + R * mix[m]['T1'] * np.log(A_USED / a_w)


tab = rows('regeneration_heat/minimum_heat_vs_temperature.csv')                       # ethanol/THF, every 5 C
for r in tab:
    t2 = float(r['regenerator_T_C'])
    assert abs(release('ethanol/THF', t2, '1 atm') - float(r['release_1atm_kJ_per_mol'])) < 0.1
    assert abs(release('ethanol/THF', t2, '0.1 bar') - float(r['release_0p1bar_kJ_per_mol'])) < 0.1
    assert abs(hold('ethanol/THF') - float(r['hold_kJ_per_mol'])) < 0.05
EVAP = float(tab[0]['boiling_kJ_per_mol'])                                  # heat of evaporation at 87 C
assert abs(EVAP + R * mix['ethanol/THF']['T1'] * np.log(1 / A_USED) - mix['ethanol/THF']['hold']) < 0.1
cross = {m: mix[m]['T1'] / (1 - mix[m]['W']['1 atm'] / mix[m]['hold']) - K0 for m in COL}

ax_a, ax_b = pg.axis(*A), pg.axis(*B)
pg.letter('a', 0.3, 1.0); pg.letter('b', B[0] - 3.5, 1.0)
YMAX = 200.0

# a: against the regeneration temperature
TX = np.linspace(140.0, 330.0, 191)
keys = []
for p in LS:
    for m in COL:
        ax_a.plot(TX, [release(m, t, p) for t in TX], color=COL[m], lw=LW, ls=LS[p], zorder=4, dash_capstyle='butt')
        keys.append((matplotlib.lines.Line2D([], [], color=COL[m], lw=LW, ls=key_dash() if p == '0.1 bar' else '-',
                                             dash_capstyle='butt', mfc=COL[m], mec=K, mew=fs.LW_EDGE, **MK[m]),
                     f'{NAME[m]}, {p}'))
        pts = sorted(t for (pp, t) in mix[m]['rel'] if pp == p)
        ax_a.plot(pts, [mix[m]['rel'][(p, t)] for t in pts], ls='none', mfc=COL[m], mec=K, mew=fs.LW_EDGE, zorder=ZP[m],
                  **MK[m])
ax_a.plot([TX[0], TX[-1]], [mix['ethanol/THF']['hold']] * 2, **HOLD_LINE)
ax_a.plot([TX[0], TX[-1]], [EVAP, EVAP], zorder=2, **fs.REF)
say(ax_a, 327.4, mix['ethanol/THF']['hold'] + 2.5, 'Single effect', ha='right', va='bottom')     # 1.2 mm inside the frame
say(ax_a, 142, EVAP - 2.5, 'Evaporation of water', va='top')
ax_a.legend([k[0] for k in keys], [k[1] for k in keys], loc='upper right', numpoints=1, **dict(fs.LEG, handlelength=HLEN))
ax_a.set_xlim(TX[0], TX[-1]); ax_a.xaxis.set_major_locator(FixedLocator([150, 200, 250, 300]))
ax_a.set_xlabel('Regeneration temperature (°C)')
fs.top_categories(ax_a, [150, 174, 244, 310], ['LP\nsteam', 'MP\nsteam', 'HP\nsteam', 'Fired\nheater'])

# b: ethanol/THF against the water left in the dried alcohol
XL = np.logspace(-2, 0, 201)                         # mol%
AW = GAMMA * XL / 100.0
m = 'ethanol/THF'
for t2 in (150.0, 310.0):
    ax_b.plot(XL, release(m, t2, '1 atm', AW), color=COL[m], lw=LW, zorder=4)
    ax_b.plot([0.1], [mix[m]['rel'][('1 atm', t2)]], ls='none', marker='o', ms=4.2, mfc=COL[m], mec=K, mew=fs.LW_EDGE, zorder=6)
ax_b.plot(XL, hold(m, AW), **HOLD_LINE)
ax_b.plot([0.1], [mix[m]['hold']], ls='none', marker='o', ms=4.2, mfc=K, mec=K, mew=fs.LW_EDGE, zorder=6)
ax_b.plot([XL[0], XL[-1]], [EVAP, EVAP], zorder=2, **fs.REF)
ax_b.plot([0.1, 0.1], [0, YMAX], zorder=1, **fs.REF)
# the value used is a reference position like the heat sources of a: named just above the frame, on their row
say(ax_b, 0.1, YMAX, 'Value used', ha='center', va='bottom',
    transform=matplotlib.transforms.offset_copy(ax_b.transData, fig=pg.fig, y=3.0, units='points'))   # baseline of 'steam'
aw_ = lambda x: GAMMA * x / 100
XE = 10 ** (-1.2 / 30.0)                             # 1.2 mm inside the right frame (30 mm per decade)
say(ax_b, XE, release(m, 150.0, '1 atm', aw_(0.5)) + 3, '150 °C', ha='right', va='bottom')          # above the curve
say(ax_b, XE, release(m, 310.0, '1 atm', aw_(0.95)) - 3, '310 °C', ha='right', va='top')
say(ax_b, XE, hold(m, aw_(0.45)) + 2.5, 'Single effect', ha='right', va='bottom')
tools.decade_axis(ax_b, 'x', XL[0], XL[-1])
ax_b.set_xlabel('Water left in the dried alcohol (mol%)')

for ax in (ax_a, ax_b):
    ax.set_ylim(0, YMAX); ax.yaxis.set_major_locator(FixedLocator([0, 50, 100, 150, 200]))
ax_a.set_ylabel('Minimum heat per mole of water (kJ)')
ax_b.tick_params(labelleft=False)

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig6')
