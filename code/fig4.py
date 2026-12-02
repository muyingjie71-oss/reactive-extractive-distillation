"""Fig. 4: cost of RED with 2-cyanopyridine.

a     RED with 2-cyanopyridine for the ethanol/THF feed (flowsheet)
b     total annual cost of RED and of the DMSO process against the water in the feed
c     total annual cost at 1 mol% water by function

Data (in data/): costs/dryer.csv, costs/tac_by_job_1pct.csv, costs/tac_ethanol_thf.csv,
    two_criteria/fig2_elements.csv
Writes figures/fig4.pdf, .svg and .png.
"""
from pathlib import Path
import numpy as np
import matplotlib
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
import figure_tools as tools
from figure_tools import fs, K, T, flow, unit

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
W, H = fs.W2, 96.0
pg = fs.Page(W, H)
rows = lambda n: tools.rows(DATA, n)
WATER = fs.TEAL
ZONE = '#9ECAE1'                                   # reaction section and reactor bed
REGEN_BG = '#F2F7FC'                               # regeneration section
YLAB = 'Total annual cost\n(thousand US\\$ per year)'
HLW = tools.LW_FLOW * 25.4 / 72 / 2
F_S = tools.F_UNIT  # unit names and stream contents in a


# a: RED with 2-cyanopyridine, units lined up by job
cv = pg.canvas(0, 0, W, 37.0)
pg.letter('a', 0.3, 1.0)
CT, CB, ST = 11.0, 27.0, 1.6  # column top and bottom, tray step
YHD, YEX, YBOT, YBOT2, YJOB = 5.6, 8.2, 29.8, 31.9, 35.2
TR = lambda k: CT + k * ST
YM, YIN = TR(5), TR(7.5)                           # feed, nitrile
WC = 5.6
DX = 9.0
XF, X1, X2 = 11.0 + DX, 40.0 + DX, 72.0 + DX
XS = 92.0 + DX                                     # the amide loop goes up here
XV, XRX, XRC, XDC, XWS, XDEC = (v + DX for v in (101.0, 111.0, 123.0, 133.0, 146.0, 139.5))
RG0, RG1 = 96.0 + DX, 151.0 + DX                   # the regeneration section
col = dict(fill=fs.BLUE_BG, tray=fs.BLUES[0], step=ST, r=1.2)
cv.add_patch(FancyBboxPatch((RG0, 3.6), RG1 - RG0, CB + 2.1 - 3.6, fc=REGEN_BG, ec='none', zorder=1,
                            boxstyle='round,pad=0,rounding_size=1.6'))
unit(cv, X1, CT, CB, WC, band=(TR(3.2), TR(7.8), ZONE), **col)           # extractive column with its reaction section
unit(cv, X2, CT, CB, WC, **col)                                          # alcohol column
YV0, YV1 = CB - 8.5, CB - 3.5
unit(cv, XV, YV0, YV1, 3.0, fs.BLUE_BG, None, r=0.6)                     # vaporizer
YR0, YR1 = CT + 2.5, CB - 3.5
unit(cv, XRX, YR0, YR1, 4.6, fs.BLUE_BG, None, r=0.8)                    # gas-phase reactor
cv.add_patch(Rectangle((XRX - 2.3, YR0 + 0.9), 4.6, YR1 - YR0 - 1.8, fc=ZONE, ec='none', zorder=2.1))
cv.text(XRX, YR0 - 0.9, 'Reactor\n310 °C', fontsize=F_S, ha='center', va='bottom', color=K, linespacing=1.0)
unit(cv, XRC, CT, CB, 3.6, **col)                                        # regeneration column
unit(cv, XDC, CT + 1.5, CB - 2.0, 3.4, **col)                            # drying stripper
unit(cv, XWS, CT + 1.5, CB - 2.0, 3.4, **col)                            # water stripper
YDEC = 8.6
unit(cv, XDEC, YDEC - 1.2, YDEC + 1.2, 5.0, fs.BLUE_BG, None, r=0.8)     # decanter
flow(cv, [(XF, YM), (X1 - WC / 2, YM)]); T(cv, XF, YM - 1.9, 'Feed')
for x, s in ((X1, 'THF'), (X2, 'Ethanol')):
    flow(cv, [(x, CT), (x, YEX), (x + 3.4, YEX)]); T(cv, x + 4.0, YEX, s)
cv.text(X1 + 3.9, TR(5.5), 'Reaction\nsection', fontsize=F_S, ha='left', va='center', color=K, linespacing=1.0)
flow(cv, [(X1, CB), (X1, YBOT), (X2 - 6.3, YBOT), (X2 - 6.3, YIN), (X2 - WC / 2, YIN)])       # bottoms to the alcohol column
cv.text(X2 - 7.3, CB - 0.1, 'Ethanol\nPicolinamide', fontsize=F_S, ha='right', va='bottom', ma='right', color=K, linespacing=1.0)
flow(cv, [(X2, CB), (X2, YBOT), (XS, YBOT), (XS, YHD), (X1 - 6.3, YHD), (X1 - 6.3, TR(1)), (X1 - WC / 2, TR(1))], fs.BLUE)
T(cv, XS - 1.0, YM, 'Picolinamide', ha='right')                         # the amide back as entrainer
flow(cv, [(XS - HLW, YBOT), (XV, YBOT), (XV, YV1)], fs.BLUE)            # amide to the vaporizer
flow(cv, [(XV, YV0), (XV, YV0 - 1.4), (XRX - 2.3, YV0 - 1.4)], fs.BLUE)
yr = (YR0 + YR1) / 2 + 2.0
flow(cv, [(XRX + 2.3, yr), (XRC - 1.8, yr)], fs.BLUE)
flow(cv, [(XRC, CB), (XRC, CB + 1.3), (XV + HLW + 0.05, CB + 1.3)], fs.BLUE)   # unconverted amide back
flow(cv, [(XRC, CT), (XRC, 6.2), (XDEC, 6.2), (XDEC, YDEC - 1.2)], fs.BLUE)   # nitrile and water
flow(cv, [(XDEC - 2.5, YDEC), (XDC, YDEC), (XDC, CT + 1.5)], fs.BLUE)        # organic phase
flow(cv, [(XDEC + 2.5, YDEC), (XWS, YDEC), (XWS, CT + 1.5)], WATER)          # water phase
flow(cv, [(XWS, CB - 2.0), (XWS, CB + 0.6), (XWS + 7.0, CB + 0.6)], WATER, lw=1.0)
T(cv, XWS + 7.6, CB + 0.6, 'Water', bold=True)
flow(cv, [(XDC, CB - 2.0), (XDC, YBOT2), (XF - 2.0, YBOT2), (XF - 2.0, YIN), (X1 - WC / 2, YIN)], fs.BLUE)   # nitrile back
T(cv, XF, YIN + 2.0, '2-Cyanopyridine')
for x, s in ((X1, 'Extractive column'), (X2, 'Alcohol column'), ((RG0 + RG1) / 2, 'Regeneration section')):
    T(cv, x, YJOB, s, size=F_S, ha='center')

# b: total annual cost against the water in the feed
R2 = 38.0
R2T, AH = R2 + 4.8, 44.0
CW = 46.0
B = (17.5, R2T, 99.0, AH); C = (W - 1.5 - CW, R2T, CW, AH)
bx = pg.axis(*B); pg.letter('b', 0.3, R2 + 1.0)
tools.decade_axis(bx, 'x', 0.1, 100)
bx.set_xlabel('Water in feed (mol%)')
c1 = rows('costs/tac_ethanol_thf.csv')
z1 = np.array([float(r['feed_water_mol_pct']) for r in c1])
d1 = np.array([float(r['DMSO_kUSD_per_yr']) for r in c1]); r1 = np.array([float(r['RED_kUSD_per_yr']) for r in c1])
open1 = np.array(['open loop' in r['note'] for r in c1])
LW = tools.LW_LINE4
pd = {r['key']: float(r['value']) for r in rows('costs/dryer.csv') if r['key'].endswith('_TAC_dryer_two_columns_kUSD_per_yr')
      or r['key'].endswith('_TAC_no_alcohol_saving_kUSD_per_yr')}
zp = np.array([0.5, 1.0, 2.0, 3.0])
p_lo = np.array([pd['x%g_base_TAC_dryer_two_columns_kUSD_per_yr' % z] for z in zp])
p_hi = np.array([pd['x%g_base_TAC_no_alcohol_saving_kUSD_per_yr' % z] for z in zp])
SENS_W = 1.5                                       # width of a sensitivity box (mm), about that of a marker, the same in b and its inset


def draw_b(ax, w_mm):
    """every series of b on ax (the main axes, or the enlarged inset with the same symbols); w_mm is the width of ax.
    The range of the sensitivity cases is a range of cost, so it is an outlined box with a light fill, not an error bar. Lines under the boxes, markers over them."""
    lo_, hi_ = ax.get_xlim(); half = 10 ** (SENS_W / 2 / (w_mm / np.log10(hi_ / lo_)))
    ax.fill_between(zp, p_lo, p_hi, color=fs.LIGHT, lw=0, zorder=0.5)
    ax.plot(zp, p_lo, **fs.line('neutral', marker='D', ms=3.4, ls=(0, (3, 1.5)), lw=LW), zorder=3.5)
    ax.plot(z1, d1, color=fs.RED, lw=LW, zorder=3)
    ax.plot(z1, r1, color=fs.BLUE, lw=LW, zorder=3.1)
    for r, z, d_ in zip(c1, z1, d1):
        if r['sensitivity_low']:
            lo, hi = float(r['sensitivity_low']) * d_, float(r['sensitivity_high']) * d_
            ax.add_patch(Rectangle((z / half, lo), z * half - z / half, hi - lo, fc=fs.BLUES[0], ec=K, lw=fs.LW_EDGE, zorder=4.5))
    ax.plot(z1, r1, **fs.marker('proposed'), zorder=5)
    ax.plot(z1[~open1], d1[~open1], **fs.marker('baseline'), zorder=5.2)
    ax.plot(z1[open1], d1[open1], **fs.marker('baseline', open_marker=True), zorder=5.2)


draw_b(bx, B[2])
YB = (600, 2350)
bx.set_ylim(*YB); bx.yaxis.set_major_locator(FixedLocator([1000, 1500, 2000])); bx.yaxis.set_major_formatter(fs.THOUSANDS)
bx.set_ylabel(YLAB); fs.ylab(bx, B[2], off_mm=9.0)
# each line named at its data (no key)
bx.text(z1[-1] * 1.25, r1[-1], 'RED', ha='left', va='center', fontsize=fs.F_TICK)
t_dm = bx.text(42.0, 1085, 'DMSO process', ha='right', va='center', fontsize=fs.F_TICK)
t_dr = bx.text(zp[0] / 1.25, p_lo[0], 'Dryer +\ntwo columns', ha='right', va='center', fontsize=fs.F_TICK, linespacing=1.0)
pf = [r for r in rows('two_criteria/fig2_elements.csv') if r['panel'] == 'e' and r['element'] == 'published feeds'][0]
pf_lo, pf_hi = float(pf['x_lo']), float(pf['x_hi'])
yb0, yb1 = 655, 695
bx.add_patch(Rectangle((pf_lo, yb0), pf_hi - pf_lo, yb1 - yb0, fc=fs.ORANGE, ec=K, lw=fs.LW_EDGE, zorder=5))
bx.text(np.sqrt(pf_lo * pf_hi), yb1 + 62, 'Published feeds', ha='center', va='center', fontsize=fs.F_TICK)
# the crowded feeds with 0.5-3 mol% water, enlarged: dashed box in b, inset with every point and the same symbols in
# the empty upper left of b. The box sits straight under the inset, so no leader lines (they would cross the numbers).
ZX, ZY = (0.44, 3.4), (770, 1190)
bx.add_patch(Rectangle((ZX[0], ZY[0]), ZX[1] - ZX[0], ZY[1] - ZY[0], fc='none', ec=fs.DARK, lw=fs.LW_EDGE,
                       ls=(0, (3.6, 2.4)), zorder=6))
I_ = (B[0] + 13.0, R2T + 2.0, 47.5, 21.5)         # inset frame (mm): its numbers 5.8 mm inside the frame of b, apart from those of b
ix = pg.axis(*I_)
ix.set_xscale('log'); ix.set_xlim(*ZX); ix.xaxis.set_major_locator(FixedLocator([0.5, 1, 2, 3]))
ix.xaxis.set_minor_locator(NullLocator()); ix.xaxis.set_major_formatter(fs.PLAIN_LOG)
ix.set_ylim(*ZY); ix.yaxis.set_major_locator(FixedLocator([800, 900, 1000, 1100]))
ix.yaxis.set_major_formatter(FuncFormatter(lambda v, p: fs.THOUSANDS(v, p) if v in (800, 1000) else ''))
draw_b(ix, I_[2])
inside = [(z, v) for z, v in list(zip(z1, d1)) + list(zip(z1, r1)) + list(zip(zp, p_lo)) + list(zip(zp, p_hi))
          if ZX[0] <= z <= ZX[1]]
assert all(ZY[0] < v < ZY[1] for _, v in inside), inside       # the inset keeps every point of the region

# c: the cost at 1 mol% water, by job and cost part
cx = pg.axis(*C); pg.letter('c', C[0] - 15.0, R2 + 1.0)
jb = {r['job']: r for r in rows('costs/tac_by_job_1pct.csv') if r['mixture'] == 'Ethanol/THF'}
BWD, OFF = 0.34, 0.19
PART_RED = (fs.REDS[0], fs.REDS[2], 'white'); PART_BLUE = (fs.BLUES[0], fs.BLUES[2], 'white')   # equipment, utilities, catalyst
totd = totr = 0.0
for k, j in enumerate(tools.JOBS):
    r = jb[tools.JOB_FILE[j]]
    pd_ = [float(r['DMSO_equipment']), float(r['DMSO_heat_and_cooling']), float(r['DMSO_catalyst'])]
    pr_ = [float(r['RED_equipment']), float(r['RED_heat_and_cooling']), float(r['RED_catalyst'])]
    td = tools.stacked(cx, k - OFF, pd_, BWD, PART_RED); tr = tools.stacked(cx, k + OFF, pr_, BWD, PART_BLUE)
    assert abs(td - float(r['DMSO_total_kUSD_per_yr'])) < 0.6 and abs(tr - float(r['RED_total_kUSD_per_yr'])) < 0.6, j
    cx.text(k, max(td, tr) + 14, f"{float(r['RED_minus_DMSO_kUSD_per_yr']):+.0f}".replace('-', '−'), fontsize=fs.F_TICK,
            ha='center', va='bottom')
    totd += td; totr += tr
assert abs(totd - d1[z1 == 1][0]) < 1.0 and abs(totr - r1[z1 == 1][0]) < 1.0      # the jobs add up to b at 1 mol%
cx.set_xlim(-0.6, 2.6)
cx.xaxis.set_major_locator(FixedLocator(range(3))); cx.set_xticklabels([j.replace(' ', '\n') for j in tools.JOBS]); tools.no_tick_marks(cx)
cx.set_ylim(0, 730); cx.yaxis.set_major_locator(FixedLocator([0, 200, 400, 600])); cx.yaxis.set_major_formatter(fs.THOUSANDS)
# y title 1.8 mm from its tick labels, as in b
cx.set_ylabel(YLAB); fs.ylab(cx, C[2], off_mm=7.1)
pair = lambda a_, b_: (Patch(fc=a_, ec=K, lw=fs.LW_EDGE), Patch(fc=b_, ec=K, lw=fs.LW_EDGE))
assert all(float(jb[tools.JOB_FILE[j]]['DMSO_catalyst']) == 0 for j in tools.JOBS)  # the DMSO process has no catalyst
no_dmso_cat = (Patch(fc='none', ec='none'), Patch(fc=PART_BLUE[2], ec=K, lw=fs.LW_EDGE))
fs.legend(cx, [no_dmso_cat, pair(PART_RED[1], PART_BLUE[1]), pair(PART_RED[0], PART_BLUE[0])],
          ['Catalyst', 'Utilities', 'Equipment'], loc='upper right', handler_map={tuple: HandlerTuple(ndivide=None, pad=0.25)},
          handlelength=2.6, borderaxespad=0.5)                                    # 1.6 mm inside the frame

pg.fig.canvas.draw(); _r = pg.fig.canvas.get_renderer()


SER = [(z1, d1), (z1, r1), (zp, p_lo), (zp, p_hi)]
mm_top = lambda t: round(H - t.get_window_extent(_r).y1 / pg.fig.dpi * 25.4, 2)
fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'fig4')
