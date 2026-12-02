"""Data of Fig. 2, the two criteria, one row per drawn element.

a  sketch, criterion 1: with the same preference for water, 2, a column with reflux makes the published split
   (99.8 % of the water removed, 0.1 % of the alcohol lost) in 19 stages (Fenske), and one reaction stage that
   removes 99.8 % of the water loses 95.5 % of the alcohol.
b  RED, criterion 1: alcohol lost by one stage that removes 99.8 % of the water, L = 1 - (1 - X)^(1/S).
   Allowed 0.1 %, so S >= 6,212. Ethylene oxide 0.44-1, 2-cyanopyridine >= 24,557.
c  MTBE, criterion 1: linear butenes lost by one stage that converts 99.9 % of the isobutene. A 1 % loss (our
   target) needs S >= 687. Sulfonic resin at 51 C >= 1,123 (Vila 1994).
d  sketch, criterion 2: per mole removed a separation handles 1/z moles of feed (1,000 at 0.1 %, 10 at 10 %), a
   reagent always one mole.
e  RED, criterion 2: cost per kmol of water against the water in the feed. Recovery column of the DMSO process
   (ethanol/THF fit over the designs with 1-34 mol% water, and the design at 0.5 mol%), steam at US$8 per GJ.
   Ethylene oxide used once (market prices) and 2-cyanopyridine regenerated (435 kJ per mol of water, no nitrile
   lost, the best case) cost the same per kmol at any feed. Published feeds 10-90 mol%.
f  boiler feedwater, criterion 2: cost per kmol of oxygen against the oxygen in the feedwater in ppm by mass.
   Deaerator: 0.5-2 kg of steam vented per tonne of water whatever its oxygen. Sodium sulfite with the blowdown for
   its sulfate: 159-943 US$ per kmol (shell boilers) and 314-5,855 (high-pressure water-tube boilers). Oxygen where
   sulfite is used: about 2 ppm in the feed tank of a shell boiler, below 20 ppb after a deaerator.
Columns: b, c: s = selectivity, y = product lost (%). e: x = water in feed (mol%), y = US$ per kmol of water,
separation y = a/z + b with z the mole fraction of water. f: x = oxygen (ppm by mass), y = US$ per kmol of oxygen,
separation y = a/x (a: 0.5 kg per t vented, b: 2 kg per t).

Writes output/two_criteria/fig2_elements.csv.
"""
import csv, json, math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D, OUT = ROOT / 'data', ROOT / 'output' / 'two_criteria' / 'fig2_elements.csv'
LIT = D / 'two_criteria' / 'literature_values.csv'
rows = lambda n: list(csv.DictReader((D / n).open(encoding='utf-8')))


def num(v):
    try:
        return float(v)
    except ValueError:
        return None


lit = {r['key']: num(r['value']) for r in csv.DictReader(LIT.open(encoding='utf-8'))}
ind = {r['key']: r['value'] for r in rows('two_criteria/industrial_reactions.csv')}
rng = lambda k: tuple(float(v) for v in ind[k].split('-'))
mk2b = {r['marker']: r for r in rows('selectivity/selectivity_markers.csv')}
mk2a = {r['marker']: r for r in rows('selectivity/column_and_one_stage.csv')}
mk3b = {r['marker']: r for r in rows('regeneration_heat/heat_sources.csv')}
fit = {r['mixture']: r for r in rows('regeneration_heat/recovery_column_fit.csv')}['ethanol/THF']
eo = [r for r in rows('costs/reagent_costs.csv') if r['reagent'] == 'ethylene oxide']
feeds = rows('published_designs/feed_water_published.csv')
s11 = json.loads((D / 'aspen' / 'dmso_ethanol_thf_0.5pct' / 'summary.json').read_text(encoding='utf-8'))

P_COL = 8.0                                       # US$ per GJ, steam of the recovery column and heat of regeneration
F_MOL_S = 100.0 * 1000 / 3600                     # feed of every design, mol/s (100 kmol/h)
G_PER_KMOL_O2 = 32000.0                           # g of oxygen per kmol
out = []


def put(panel, element, kind, note, **kw):
    r = dict(panel=panel, element=element, kind=kind, s_lo='', s_hi='', x_lo='', x_hi='', y_lo='', y_hi='', a='', b='', note=note)
    for k, v in kw.items():
        r[k] = '%.6g' % v
    out.append(r)


def need(left, lost):
    """least selectivity of one stage that leaves the fraction `left` of the component and loses the fraction `lost`"""
    return math.log(left) / math.log(1 - lost)


def lost_at(left, s):
    return 1 - left ** (1 / s)


# b, c: criterion 1
t = mk2a['target']
left_red, l_red = float(t['water_left_pct']) / 100, float(t['alcohol_lost_pct']) / 100
s_red = need(left_red, l_red)
assert abs(s_red - float(mk2b['one stage requirement']['selectivity'])) < 1, s_red
put('b', 'one stage', 'law', 'alcohol lost by one stage that removes 99.8 % of the water; a = fraction of the water left',
    a=left_red, y_lo=100 * l_red, s_lo=s_red, s_hi=s_red)
e = mk2b['ethylene oxide, measured']
put('b', 'ethylene oxide', 'reagent, range', 'Weibull 1954, Brown 1960 (Supplementary Table 3)',
    s_lo=float(e['selectivity_from']), s_hi=float(e['selectivity_to']),
    y_lo=100 * lost_at(left_red, float(e['selectivity_to'])), y_hi=100 * lost_at(left_red, float(e['selectivity_from'])))
s = float(mk2b['2-cyanopyridine, alcohol reaction not detected']['selectivity'])
put('b', '2-cyanopyridine', 'reagent, lower bound', 'Honda 2013 (Methods); point on the law, arrow to higher selectivity',
    s_lo=s, s_hi=s, y_lo=100 * lost_at(left_red, s), y_hi=100 * lost_at(left_red, s))

left_mtbe, l_mtbe = 1 - lit['mtbe_conversion_min_pct'] / 100, 0.01
s_mtbe = need(left_mtbe, l_mtbe)
assert abs(s_mtbe - float(ind['mtbe_S_required_999_1pct'])) < 0.5, s_mtbe
put('c', 'one stage', 'law', 'linear butenes lost by one stage that converts 99.9 % of the isobutene (US 6657090); allowed 1 % '
    '(our target); a = fraction of the isobutene left', a=left_mtbe, y_lo=100 * l_mtbe, s_lo=s_mtbe, s_hi=s_mtbe)
s = float(ind['mtbe_vila_51C_S_lower_bound'])
put('c', 'sulfonic resin', 'reagent, lower bound', 'macroporous sulfonic resin at 51 C, methanol in excess (Vila 1994); point on '
    'the law, arrow to higher selectivity', s_lo=s, s_hi=s, y_lo=100 * lost_at(left_mtbe, s), y_hi=100 * lost_at(left_mtbe, s))

# e: criterion 2 for RED
a_kj, b_kj = float(fit['a_over_F_kJ_per_mol_feed']), float(fit['b_kJ_per_mol_water'])
A, B = a_kj * P_COL / 1000, b_kj * P_COL / 1000                       # US$ per kmol of water = A/z + B
put('e', 'recovery column', 'separation, y = a/z + b', 'steam of the recovery column of the DMSO process, ethanol/THF fit '
    '(Methods), US$8 per GJ; solid over the designs of 1-34 mol%, dashed outside', a=A, b=B, x_lo=1.0, x_hi=34.0)
for r in rows('regeneration_heat/recovery_column_per_mol.csv'):
    if r['mixture'] == 'ethanol/THF' and r['kind'] == 'Aspen point':
        z, q = float(r['feed_water_mol_pct']), float(r['kJ_per_mol_water'])
        if any(o['element'] == 'recovery column, design' and float(o['x_lo']) == z for o in out):
            continue                                                  # the file lists 1 and 2 mol% twice
        put('e', 'recovery column, design', 'point, open' if r['DMSO_loop'] == 'open' else 'point',
            'Aspen design, US$8 per GJ', x_lo=z, x_hi=z, y_lo=q * P_COL / 1000, y_hi=q * P_COL / 1000)
q05 = s11['QR_ERC'] / (F_MOL_S * s11['water'])                         # kJ per mole of water, design at 0.5 mol%
put('e', 'recovery column, design', 'point', 'design of the DMSO process at 0.5 mol%% water (Aspen), %.0f kJ per mol' % q05,
    x_lo=100 * s11['water'], x_hi=100 * s11['water'], y_lo=q05 * P_COL / 1000, y_hi=q05 * P_COL / 1000)
g = [float(r['gross_USD_per_kmol_water']) for r in eo]
put('e', 'ethylene oxide', 'reagent, band', 'EO used once, Nov 2025 and Apr-Jun 2026 prices (Extended Data Table 1)',
    y_lo=min(g), y_hi=max(g))
q = float(mk3b['2-cyanopyridine, regeneration as designed']['kJ_per_mol_water'])
put('e', '2-cyanopyridine', 'reagent, line', 'heat of regeneration as designed, %g kJ per mol of water, US$8 per GJ, no nitrile lost' % q,
    y_lo=q * P_COL / 1000, y_hi=q * P_COL / 1000)
z_at = lambda c: 100 * A / (c - B)                                    # mol% water at which the column costs c per kmol
put('e', 'ethylene oxide, break-even', 'break-even', 'water at which EO used once costs as much as the steam of the column',
    x_lo=z_at(max(g)), x_hi=z_at(min(g)), y_lo=min(g), y_hi=max(g))
put('e', '2-cyanopyridine, break-even', 'break-even', 'water at which the regeneration costs as much as the steam of the column',
    x_lo=z_at(q * P_COL / 1000), x_hi=z_at(q * P_COL / 1000), y_lo=q * P_COL / 1000, y_hi=q * P_COL / 1000)
put('e', 'published feeds', 'feed band', 'water in the feeds of the published designs',
    x_lo=min(float(r['feed_water_from_mol_pct']) for r in feeds), x_hi=max(float(r['feed_water_to_mol_pct']) for r in feeds))

# f: criterion 2 for boiler feedwater
vent = rng('o2_deaerator_vent_cost')                                  # US$ per tonne of feedwater, 0.5 and 2 kg of steam
dA, dB = vent[0] * G_PER_KMOL_O2, vent[1] * G_PER_KMOL_O2          # US$ per kmol of oxygen = a / ppm (a tonne holds ppm grams)
put('f', 'deaerator', 'separation, y = a/x', 'steam vented, 0.5 (a) and 2 (b) kg per t of water (Spirax Sarco 2007), '
    'US$7.78 per GJ, per kmol of oxygen at x ppm', a=dA, b=dB)
sh, wt = rng('o2_sulfite_cost_shell_10bar_per_kmol'), rng('o2_sulfite_cost_watertube_900_1200psig_per_kmol')
put('f', 'sodium sulfite', 'reagent, band', 'with the blowdown for its sulfate: shell boilers %g-%g, high-pressure water-tube '
    'boilers %g-%g US$ per kmol of oxygen (Methods)' % (sh + wt), y_lo=min(sh + wt), y_hi=max(sh + wt))
lo, hi = dA / max(sh + wt), dB / min(sh + wt)
for k, (b0, b1) in (('shell', rng('o2_breakeven_shell_10bar')), ('water-tube', rng('o2_breakeven_watertube_900_1200psig'))):
    c0, c1 = (sh if k == 'shell' else wt)
    assert abs(dA / c1 - b0) / b0 < 0.08 and abs(dB / c0 - b1) / b1 < 0.03, (k, dA / c1, dB / c0, b0, b1)
put('f', 'sodium sulfite, break-even', 'break-even', 'oxygen at which sulfite costs as much as the steam a deaerator vents, '
    'both kinds of boiler (shell 0.35-8.2 ppm, water-tube 0.06-4.2 ppm)', x_lo=lo, x_hi=hi, y_lo=min(sh + wt), y_hi=max(sh + wt))
put('f', 'after deaerator', 'use', 'oxygen a deaerator leaves, below 20 ppb (Spirax Sarco 2007); sulfite removes the rest',
    x_hi=lit['o2_deaerator_ppb'] / 1000)
put('f', 'feed tank', 'use', 'oxygen left in the feed tank of a shell boiler at 85-90 C, about 2 ppm (Spirax Sarco 2007)',
    x_lo=lit['o2_feedtank_ppm'], x_hi=lit['o2_feedtank_ppm'])

# a, d: sketches
alpha = 2.0                                                         # relative volatility of the column in panel a
stages = math.log((1 - left_red) / left_red * (1 - l_red) / l_red) / math.log(alpha)   # Fenske, total reflux
assert math.ceil(stages) == 19, stages
put('a', 'column', 'schematic', 'relative volatility (a) and Fenske stages at total reflux (b) for the published split',
    a=alpha, b=math.ceil(stages))
l_alpha = 1 - left_red ** (1 / alpha)                                 # one stage with the preference of the column
put('a', 'reaction stage', 'schematic', 'one reaction stage with the same preference (selectivity 2) that removes 99.8 % of the '
    'water loses this share of the alcohol (y, %)', s_lo=alpha, s_hi=alpha, y_lo=100 * l_alpha, y_hi=100 * l_alpha)
for z in (0.001, 0.1):
    put('d', 'feed per mole removed', 'schematic', 'moles of feed a separation handles per mole removed (a) at mole fraction z; '
        'a reagent: one mole (b)', x_lo=100 * z, x_hi=100 * z, a=1 / z, b=1)

# results and consistency tests
print('b: RED needs S = %.0f; EO loses %.1f-%.1f %% of the alcohol; 2-cyanopyridine at >= %.0f loses <= %.4f %%' % (
    s_red, *[100 * lost_at(left_red, v) for v in (1.0, 0.44)], 24557, 100 * lost_at(left_red, 24557)))
print('c: MTBE needs S = %.1f; sulfonic resin >= %.0f loses <= %.3f %%' % (s_mtbe, float(ind['mtbe_vila_51C_S_lower_bound']),
      100 * lost_at(left_mtbe, float(ind['mtbe_vila_51C_S_lower_bound']))))
print('e: EO used once pays below %.3f-%.3f mol%% water, 2-cyanopyridine below %.2f mol%%; column at 0.5 mol%% %.0f kJ/mol = %.2f US$ '
      '(fit %.2f)' % (z_at(max(g)), z_at(min(g)), z_at(q * P_COL / 1000), q05, q05 * P_COL / 1000, A / 0.005 + B))
print('f: sulfite pays below %.3g-%.3g ppm; deaerator at 20 ppb %.0f-%.0f and at 2 ppm %.0f-%.0f US$ per kmol' % (
    lo, hi, dA / 0.02, dB / 0.02, dA / 2, dB / 2))
assert abs(z_at(max(g)) - 0.13) < 0.006 and abs(z_at(min(g)) - 0.21) < 0.006 and abs(z_at(q * P_COL / 1000) - 2.36) < 0.01
assert abs(lo - 0.056) < 0.001 and abs(hi - 8.2) < 0.05
OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open('w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), lineterminator='\n'); w.writeheader(); w.writerows(out)
print('wrote', OUT, len(out), 'rows')
