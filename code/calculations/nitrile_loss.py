"""Cost of the nitrile that regeneration does not return, added to the total annual cost (TAC) of RED.

The regeneration section follows the dehydration of picolinamide over Cs/SiO2 at 583 K and 40 kPa (Yuan et al.,
J. Catal. 461, 117016 (2026)): 71 % conversion per pass, 67 % yield and, as given in the abstract, 97 % selectivity to
2-cyanopyridine. By the selectivity, 3 % of the nitrile that the hydration consumed is lost per mole of water removed,
and by the yield 1 - 67/71 = 5.6 %. Losses of 0.1 % and 1 % per cycle are added for comparison.
Make-up = 100 kmol/h x water fraction x 8,000 h x loss x 104.11 kg/kmol x price, with 2-cyanopyridine at US$3.6-16
per kg (costs/reagent_costs.csv). The TACs without make-up are those of costs/tac_ethanol_thf.csv and
costs/tac_acetone_methanol.csv. The last rows give the loss per cycle at which the make-up is 1 % of the TAC of RED
at 1 mol% water.

Writes output/costs/nitrile_loss.csv.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D, OUT = ROOT / 'data', ROOT / 'output' / 'costs' / 'nitrile_loss.csv'
MW, HOURS, FEED = 104.11, 8000.0, 100.0          # kg/kmol 2-cyanopyridine, h per year, kmol/h feed
SEL, CONV, YIELD, T_K = 0.97, 0.71, 0.67, 583.0  # J. Catal. 461 (2026) 117016, best conditions
LOSS_SEL, LOSS_YIELD = round(1 - SEL, 4), round(1 - YIELD / CONV, 4)
LOSSES = (0.001, 0.01, LOSS_SEL, LOSS_YIELD)     # nitrile lost per cycle: 0.1 %, 1 %, by the selectivity, by the yield
NOTE = {LOSS_SEL: 'measured: 97% selectivity at 71% conversion, 583 K (J. Catal. 461 (2026) 117016)',
        LOSS_YIELD: 'measured: 67% yield at 71% conversion, 583 K, loss 1 - 67/71 (J. Catal. 461 (2026) 117016)'}
price = sorted({float(r['reagent_USD_per_t']) / 1000.0 for r in csv.DictReader((D / 'costs' / 'reagent_costs.csv').open(encoding='utf-8'))
                if r['reagent'].startswith('2-cyanopyridine')})
assert price == [3.6, 16.0], price
out = []
for mix, fn in (('ethanol/THF', 'costs/tac_ethanol_thf.csv'), ('acetone/methanol', 'costs/tac_acetone_methanol.csv')):
    for r in csv.DictReader((D / fn).open(encoding='utf-8')):
        w = float(r['feed_water_mol_pct'])
        if w > 3:
            continue
        red, dmso = float(r['RED_kUSD_per_yr']), float(r['DMSO_kUSD_per_yr'])
        for loss in LOSSES:
            for p in price:
                per_kmol = loss * MW * p
                k = FEED * w / 100.0 * HOURS * per_kmol / 1000.0
                out.append(dict(mixture=mix, feed_water_mol_pct=w, loss_per_cycle=loss, price_USD_per_kg=p,
                                nitrile_USD_per_kmol_water=round(per_kmol, 3), nitrile_kUSD_per_yr=round(k, 2),
                                RED_kUSD_no_loss=red, RED_kUSD_with_loss=round(red + k, 1), DMSO_kUSD=dmso,
                                RED_to_DMSO_no_loss=round(red / dmso, 4), RED_to_DMSO_with_loss=round((red + k) / dmso, 4),
                                note=NOTE.get(loss, '')))
# loss per cycle at which the make-up is 1 % of the TAC of RED at 1 mol% water (ethanol/THF)
red1 = [x for x in out if x['mixture'] == 'ethanol/THF' and x['feed_water_mol_pct'] == 1.0][0]['RED_kUSD_no_loss']
for p in price:
    lim = 0.01 * red1 * 1000.0 / (FEED * 0.01 * HOURS * MW * p)
    out.append(dict(mixture='ethanol/THF', feed_water_mol_pct=1.0, loss_per_cycle=round(lim, 6), price_USD_per_kg=p,
                    nitrile_USD_per_kmol_water=round(lim * MW * p, 3), nitrile_kUSD_per_yr=round(0.01 * red1, 2),
                    RED_kUSD_no_loss=red1, RED_kUSD_with_loss='', DMSO_kUSD='', RED_to_DMSO_no_loss='', RED_to_DMSO_with_loss='',
                    note='loss per cycle at which the nitrile make-up is 1% of the TAC of RED'))
OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open('w', newline='', encoding='utf-8') as f:
    wr = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\n'); wr.writeheader(); wr.writerows(out)
for x in out:
    if x['loss_per_cycle'] in NOTE and x['feed_water_mol_pct'] == 1.0 or x['note'].startswith('loss per'):
        print(x['mixture'], x['feed_water_mol_pct'], x['loss_per_cycle'], x['price_USD_per_kg'], x['nitrile_USD_per_kmol_water'],
              x['nitrile_kUSD_per_yr'], x['RED_to_DMSO_with_loss'])
