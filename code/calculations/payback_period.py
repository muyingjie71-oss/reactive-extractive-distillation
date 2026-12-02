"""Total annual cost (TAC) with payback periods of 3, 5 and 10 years: TAC = capital / years + energy + catalyst.

At 1 mol% water both mixtures use the cost by job (costs/tac_by_job_1pct.csv), and ethanol/THF at the other water
contents uses the rounded cost parts of costs/heat_and_cost_parts.csv.

Writes output/costs/payback_period.csv.
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D, OUT = ROOT / 'data', ROOT / 'output' / 'costs' / 'payback_period.csv'
out = []
for mix in ('Ethanol/THF', 'Acetone/methanol'):
    jb = [r for r in csv.DictReader((D / 'costs' / 'tac_by_job_1pct.csv').open(encoding='utf-8')) if r['mixture'] == mix]
    for n in (3, 5, 10):
        t = {f: sum(3 * float(r[f + '_equipment']) for r in jb) / n + sum(float(r[f + '_heat_and_cooling']) + float(r[f + '_catalyst']) for r in jb)
             for f in ('DMSO', 'RED')}
        out.append(dict(mixture=mix, feed_water_mol_pct=1, payback_years=n, DMSO_kUSD=round(t['DMSO'], 1), RED_kUSD=round(t['RED'], 1),
                        RED_to_DMSO=round(t['RED'] / t['DMSO'], 4), source='costs/tac_by_job_1pct.csv'))
rows = list(csv.DictReader((D / 'costs' / 'heat_and_cost_parts.csv').open(encoding='utf-8')))
by = {(int(r['feed_water_mol_pct']), r['flowsheet']): r for r in rows}
for w in sorted({k[0] for k in by}):
    if w == 1:
        continue
    t = {}
    for f in ('DMSO', 'RED'):
        r = by[(w, f)]
        cap = 3 * float(r['capital_over_3_kUSD'])
        t[f] = {n: cap / n + float(r['energy_kUSD']) + float(r['catalyst_kUSD']) for n in (3, 5, 10)}
    for n in (3, 5, 10):
        out.append(dict(mixture='Ethanol/THF', feed_water_mol_pct=w, payback_years=n, DMSO_kUSD=round(t['DMSO'][n], 1), RED_kUSD=round(t['RED'][n], 1),
                        RED_to_DMSO=round(t['RED'][n] / t['DMSO'][n], 4), source='costs/heat_and_cost_parts.csv (rounded parts)'))
OUT.parent.mkdir(parents=True, exist_ok=True)
with OUT.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\n'); w.writeheader(); w.writerows(out)
for r in out[:6]:
    print(r['mixture'], r['payback_years'], r['RED_to_DMSO'])
