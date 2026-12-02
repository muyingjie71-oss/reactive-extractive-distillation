"""Extended Data Fig. 5: amides of 41 nitriles against the best conventional entrainer in the 40 mixtures.

Data (in data/): screening/amide_mixture_pairs.csv, screening/mixture_tests.csv, screening/mixtures.csv,
    screening/water_miscible_two_by_two.csv
Writes figures/extended_data_fig5.pdf, .svg and .png.
"""
import re
from pathlib import Path
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle
import figure_tools as tools
from figure_tools import fs, K

ROOT = Path(__file__).resolve().parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'figures'
tools.setup()
rows = lambda n: tools.rows(DATA, n)
PIC = '2-cyanopyridine'
F_CELL = tools.F_UNIT                               # 6 pt: row and column names of the map (dense labels)
NO, XTAL, TMU = '#F0F0F0', '#969696', '#CCCCCC'     # target not reached, crystallizes, melting point unknown
STEPS = ((1.0, '#08306B', 'Less than 1.0'), (1.5, '#08519C', '1.0–1.5'), (2.0, '#2171B5', '1.5–2.0'),
         (3.0, '#4292C6', '2.0–3.0'), (np.inf, '#6BAED6', '3.0 or more'))
DESIGNED = ('ethanol/THF', 'acetone/methanol')
SMILES_NAME = {                                     # nitriles that the library gives as SMILES only (patent templates)
    'COc1cc(C#N)cc(OC)c1': '3,5-dimethoxybenzonitrile', 'COc1ccc(C#N)cn1': '5-cyano-2-methoxypyridine',
    'Cc1cc(C#N)cc(CC#N)c1': '3-(cyanomethyl)-5-methylbenzonitrile', 'Cc1cc(C)c(CC#N)c(C)c1': 'mesitylacetonitrile',
    'Cc1ccc(C#N)cn1': '5-cyano-2-methylpyridine', 'Cc1cccnc1C#N': '2-cyano-3-methylpyridine',
    'Cc1ccnc(C#N)c1': '2-cyano-4-methylpyridine', 'Cc1ccncc1C#N': '3-cyano-4-methylpyridine',
    'N#Cc1nccc2ccccc12': '1-cyanoisoquinoline'}


def cap(s):
    """first letter capital, not a locant (2-Cyanopyridine, 3,5-Dimethoxybenzonitrile)"""
    i_ = next(i for i, ch in enumerate(s) if ch.isalpha())
    return s[:i_] + s[i_].upper() + s[i_ + 1:]


def pretty(m):
    """name of a mixture as the text writes it: first letter capital (n-Butanol, 1,4-Dioxane), n- and tert- in italics
    wherever they stand (methyl tert-butyl ether)"""
    pre = next((p_ for p_ in ('n-', 'tert-') if m.startswith(p_)), '')
    s = pre + cap(m[len(pre):])
    return re.sub(r'(?<![A-Za-z])(n|tert)-', lambda g: f'$\\mathit{{{g.group(1)}}}$-', s)


by_name = {r['mixture']: r for r in rows('screening/mixture_tests.csv')}
norm = lambda s: s.replace(' / ', '/').replace('tetrahydrofuran', 'THF')
ps = {norm(r['pair']): r for r in rows('screening/mixtures.csv')}
prod = [r for r in rows('screening/amide_mixture_pairs.csv') if r['reaction_class'] == 'nitrile hydration']
assert set(ps) == set(by_name) and len(by_name) == 40 and len(prod) == 40 * 41
cell = {}                                           # (mixture, nitrile) -> ('no' | 'xtal' | 'tmu' | 'ok', ratio)
for r in prod:
    m, n = norm(r['pair']), r['reagent_name']
    if r['good_enough'] == 'True':
        cell[(m, n)] = ('ok', float(r['x_worse']) / float(ps[m]['best_conventional_x']))
    elif r['reaches'] == 'True':
        assert r['soluble'] in ('no', 'Tm unknown'), r['soluble']
        cell[(m, n)] = ('xtal' if r['soluble'] == 'no' else 'tmu', None)
    else:
        cell[(m, n)] = ('no', None)
M = list(by_name)
NITS = sorted({r['reagent_name'] for r in prod})
assert len(NITS) == 41 and PIC in NITS and set(SMILES_NAME) <= set(NITS)
best = {m: min([v[1] for (mm, n), v in cell.items() if mm == m and v[0] == 'ok'], default=np.inf) for m in M}
dry = set()
for r in rows('screening/water_miscible_two_by_two.csv'):              # water splits off, but stays dissolved in feeds with 1-3 mol% water
    dry |= {s.strip() for s in r['dry_feed_only'].split('|') if s.strip()}
PHASE = lambda m: by_name[m]['water_phase']
dissolved = [m for m in M if PHASE(m) == 'homogeneous' or m in dry]
maybe = [m for m in M if PHASE(m) == 'maybe decantable']
splits = [m for m in M if PHASE(m) == 'decantable' and m not in dry]
assert (len(dissolved), len(maybe), len(splits)) == (11, 12, 17)
n_work = lambda m: sum(cell[(m, n)][0] == 'ok' for n in NITS)
GROUPS = []
for gname, ms in (('Water stays dissolved', dissolved), ('Water may split off', maybe), ('Water splits off', splits)):
    GROUPS.append((f'{gname} ({len(ms)})', sorted(ms, key=lambda m: (best[m], -n_work(m), m))))
n_ok = {n: sum(cell[(m, n)][0] == 'ok' for m in M) for n in NITS}
n_reach = {n: sum(cell[(m, n)][0] != 'no' for m in M) for n in NITS}
COLS = [PIC] + sorted((n for n in NITS if n != PIC), key=lambda n: (-n_ok[n], -n_reach[n], SMILES_NAME.get(n, n)))
count = {k: sum(v[0] == k for v in cell.values()) for k in ('ok', 'xtal', 'tmu', 'no')}
ratios = np.array([v[1] for v in cell.values() if v[0] == 'ok'])
fin = [best[m] for m in M if np.isfinite(best[m])]
less = sorted(m for m in M if best[m] < 1)
assert len(fin) == 26 and round(float(np.median(fin)), 1) == 1.5 and len(less) == 4
assert round(cell[('ethanol/THF', PIC)][1], 2) == 1.39 and round(cell[('acetone/methanol', PIC)][1], 2) == 0.89
assert best['ethanol/THF'] == cell[('ethanol/THF', PIC)][1] and best['acetone/methanol'] == cell[('acetone/methanol', PIC)][1]
acr = [round(cell[(m, 'acrylonitrile')][1], 1) for m in DESIGNED]
nic = sum(cell[(m, '3-cyanopyridine')][0] == 'xtal' for m in M if PHASE(m) == 'homogeneous')
assert acr == [2.0, 1.3] and nic == 5


def colour(m, n):
    kind, ra = cell[(m, n)]
    if kind == 'ok':
        return next(c for hi, c, _ in STEPS if ra < hi)
    return {'xtal': XTAL, 'tmu': TMU, 'no': NO}[kind]


# layout from the size of the names
probe = plt.figure(figsize=(7, 7)); rr = probe.canvas.get_renderer()


def width_mm(s, size):
    t = probe.text(0, 0, s, fontsize=size); w_ = t.get_window_extent(rr).width / probe.dpi * 25.4; t.remove(); return w_


ROWW = max(width_mm(pretty(m), F_CELL) for m in M)
COLH = max(width_mm(cap(SMILES_NAME.get(n, n)), F_CELL) for n in NITS)
plt.close(probe)
W = fs.W2
CW, CH, GAP_PIC = 2.65, 2.45, 1.2                  # cell width and height, gap after the 2-cyanopyridine column (mm)
HEAD, GGAP = 3.4, 1.4                              # header line of a group, gap before the next group
X0 = 1.0 + ROWW + 1.2                              # left edge of the map
TOP = 1.5 + 4.2 + COLH + 0.9                       # column title, column names, then the map
xc = lambda j: X0 + j * CW + (GAP_PIC if j > 0 else 0.0)
XR = xc(len(COLS))                                 # right edge of the map
H = TOP + sum(HEAD + len(ms) * CH for _, ms in GROUPS) + GGAP * (len(GROUPS) - 1) + 1.5
pg = fs.Page(W, H)
cv = pg.canvas(0, 0, W, H)
T = lambda x, y, s, **kw: tools.T(cv, x, y, s, **kw)

# the map
for j, n in enumerate(COLS):
    cv.text(xc(j) + CW / 2, TOP - 0.9, cap(SMILES_NAME.get(n, n)), fontsize=F_CELL, rotation=90, ha='center', va='bottom',
            color=K)
T((xc(1) + XR) / 2, 1.5 + 1.6, 'Nitrile whose amide is the entrainer', size=fs.F_LAB, ha='center')
y = TOP
row_y, head_y = {}, []
for gname, ms in GROUPS:
    head_y.append(y + HEAD / 2 + 0.2)
    T(1.0, head_y[-1], gname, size=fs.F_TICK)
    y += HEAD
    for m in ms:
        row_y[m] = y
        cv.text(X0 - 1.2, y + CH / 2, pretty(m), fontsize=F_CELL, ha='right', va='center_baseline', color=K)
        for j, n in enumerate(COLS):
            cv.add_patch(Rectangle((xc(j), y), CW, CH, fc=colour(m, n), ec='white', lw=0.35, zorder=2))
        y += CH
    y += GGAP
for m in DESIGNED:                                  # the two mixtures designed in full
    yy = row_y[m] + CH / 2
    cv.add_patch(Polygon([(XR + 0.6, yy), (XR + 2.4, yy - 1.0), (XR + 2.4, yy + 1.0)], closed=True, fc=K, ec='none', zorder=3))

# key, right of the map
XK, SW, SH = XR + 5.5, CW, CH                      # a swatch is a cell
yk = head_y[1]                                     # first line of the key on the line of the second group's name
for s in ('Amide needed', 'relative to the best', 'conventional entrainer'):
    T(XK, yk, s); yk += 2.7
yk += 1.0
for hi, c, lab in STEPS:
    cv.add_patch(Rectangle((XK, yk - SH / 2), SW, SH, fc=c, ec=K, lw=fs.LW_EDGE, zorder=3))
    T(XK + SW + 1.2, yk, lab); yk += 3.2
yk += 2.0
for c, lab in ((XTAL, 'Crystallizes'), (TMU, 'Melting point unknown'), (NO, 'Target not reached')):
    cv.add_patch(Rectangle((XK, yk - SH / 2), SW, SH, fc=c, ec=K, lw=fs.LW_EDGE, zorder=3))
    T(XK + SW + 1.2, yk, lab); yk += 3.2
yk += 0.6
xt = XK + SW / 2                                   # the triangle of the key centred on the swatches, drawn as on the map
cv.add_patch(Polygon([(xt - 0.9, yk), (xt + 0.9, yk - 1.0), (xt + 0.9, yk + 1.0)], closed=True, fc=K, ec='none', zorder=3))
T(XK + SW + 1.2, yk, 'Designed in full')
assert max(t.get_window_extent().x1 for t in cv.texts) / pg.fig.dpi * 25.4 < W - 0.5    # the key stays on the page

fs.finish_axes(pg.fig)                    # tick direction and pads first, they move the tick labels
pg.save(OUT, 'extended_data_fig5')
