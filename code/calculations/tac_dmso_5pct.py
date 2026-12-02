"""Total annual cost (TAC) of the DMSO process for ethanol/THF with 5 mol% water, loop closed.

Same method as total_annual_cost.py: the TAC by job at 1 mol% water (costs/tac_by_job_1pct.csv) plus the change
between the TACs recomputed from the Aspen results at 5 mol% (aspen/dmso_ethanol_thf_5pct) and at 1 mol%
(aspen/dmso_ethanol_thf_1pct), job by job, for the total, the equipment and the heat and cooling.

Writes output/costs/tac_dmso_5pct.csv.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA, OUT = ROOT / 'data', ROOT / 'output' / 'costs' / 'tac_dmso_5pct.csv'
MARK = '# recomputed TAC against the TAC of the paper at 1 mol% water'

# the cost functions of total_annual_cost.py, without its main part
src = (HERE / 'total_annual_cost.py').read_text(encoding='utf-8')
assert MARK in src
g = {'__name__': 'total_annual_cost', '__file__': str(HERE / 'total_annual_cost.py')}
exec(compile(src.split(MARK)[0], 'total_annual_cost.py', 'exec'), g)
ASPEN = DATA / 'aspen'
dm1 = g['dmso_tac'](ASPEN / 'dmso_ethanol_thf_1pct' / 'profiles.csv', ASPEN / 'dmso_ethanol_thf_1pct' / 'duties.csv', 'PART 1b closed')
dm5 = g['dmso_tac'](ASPEN / 'dmso_ethanol_thf_5pct' / 'profiles.csv', ASPEN / 'dmso_ethanol_thf_5pct' / 'duties.csv', 'FINAL closed')
pub = {r['job']: r for r in g['rows'](DATA / 'costs' / 'tac_by_job_1pct.csv') if r['mixture'] == 'Ethanol/THF'}
out = []
tot = dict(total=0.0, equipment=0.0, heat=0.0, hot=0.0)
for j in ('First column', 'Alcohol column', 'Water removal'):
    p = pub[j]
    row = dict(job=j)
    for part, col in (('total', 'DMSO_total_kUSD_per_yr'), ('equipment', 'DMSO_equipment'), ('heat', 'DMSO_heat_and_cooling')):
        row[part + '_kUSD_per_yr'] = round(float(p[col]) + dm5[j][part] - dm1[j][part], 2)
        tot[part] += row[part + '_kUSD_per_yr']
    row['hot_utility_kW'] = round(dm5[j]['hot'], 1); tot['hot'] += dm5[j]['hot']
    row['note'] = '1 %% value %.1f + recomputed %.1f - %.1f' % (float(p['DMSO_total_kUSD_per_yr']), dm5[j]['total'], dm1[j]['total'])
    out.append(row)
out.append(dict(job='all', total_kUSD_per_yr=round(tot['total'], 1), equipment_kUSD_per_yr=round(tot['equipment'], 1),
                heat_kUSD_per_yr=round(tot['heat'], 1), hot_utility_kW=round(tot['hot'], 1), note='loop closed'))
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\n'); w.writeheader(); w.writerows(out)
for r in out:
    print(r)
