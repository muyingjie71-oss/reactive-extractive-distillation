"""Minimum heat of regeneration, break-even concentrations and regeneration by reactive distillation.

Minimum heat of regeneration (Fig. 6, Extended Data Fig. 6):
  any number of effects:  Q >= W / (1 - T1/T2), W = R T1 ln[p2 / (a_w p_sat(T1))]  (van 't Hoff at constant loading)
  single effect:          Q >= max(the bound above, dH_vap(T1) + R T1 ln(1/a_w))
  Regenerator temperatures 150, 174, 244, 270, 310, 350 and 400 C, release at 1 atm.
  Break-even with the recovery column of the DMSO process: q = a/(F z) + b, so z = (a/F) / (q - b), with the fits
  of the recovery column (Methods): ethanol/THF a = 263.8 kW, b = 8.99 kW per mol%, acetone/methanol a = 183.6 kW,
  b = 9.56 kW per mol%, F = 100 kmol/h. Also an illustrative pairing in which both sides use two effects: column
  heat x 0.5, regenerator at the bound for any number of effects.

Regeneration by reactive distillation (Ohno et al., Green Chem. 2021): 1.35-3.16 MJ per kg of dimethyl carbonate,
one mole of water per mole of DMC (90.08 g/mol), that is 121.6-284.7 kJ per mole of water.
  (a) break-even for water removal alone;
  (b) break-even for the whole process after heat integration, interpolated between the RED design (435 kJ/mol) and
      the reaction heat only (104 kJ/mol) of Extended Data Fig. 7b;
  (c) TAC at 1-34 mol% water if only the energy of the regeneration section scales with q (equipment unchanged),
      from the water-removal job at 1 mol% (heat and cooling 31.3 kUS$/yr, in proportion to the water) and the TACs
      in costs/tac_ethanol_thf.csv.

Writes output/regeneration_heat/minimum_heat_and_break_even.csv and reactive_distillation_route.csv.
"""
import csv, math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA, OUT = ROOT / 'data', ROOT / 'output' / 'regeneration_heat'
OUT.mkdir(parents=True, exist_ok=True)
R = 8.314462618e-3            # kJ/(mol K)
F = 100.0 * 1000 / 3600       # mol/s


def rows(n):
    with open(DATA / n, newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


fit = {r['mixture']: r for r in rows('regeneration_heat/recovery_column_fit.csv')}
MIX = {
    'ethanol/THF':      dict(T1=360.15, psat=62.4, hold=59.9, a=float(fit['ethanol/THF']['fixed_heat_a_kW']),
                             b=float(fit['ethanol/THF']['slope_kW_per_mol_pct']), zmax=34.0),
    'acetone/methanol': dict(T1=347.15, psat=36.9, hold=59.8, a=float(fit['acetone/methanol']['fixed_heat_a_kW']),
                             b=float(fit['acetone/methanol']['slope_kW_per_mol_pct']), zmax=10.0),
}
A_W, P2 = 0.002, 101.325


def breakeven(m, q, column_factor=1.0):
    """water mole percent below which a regenerator needing q kJ/mol beats the recovery column"""
    aF = column_factor * m['a'] / F               # kJ per mol of feed
    b = column_factor * m['b'] / (F / 100)        # kJ per mol of water
    return 100 * aF / (q - b) if q > b else float('inf')


# ---- minimum heat of regeneration and break-even concentrations
out48 = []
for name, m in MIX.items():
    T1 = m['T1']
    W = R * T1 * math.log(P2 / (A_W * m['psat']))
    for T2c in (150, 174, 244, 270, 310, 350, 400):
        T2 = T2c + 273.15
        tier1 = W / (1 - T1 / T2)
        tier2 = max(tier1, m['hold'])
        z1, z2 = breakeven(m, tier1), breakeven(m, tier2)
        z1_2eff = breakeven(m, tier1, column_factor=0.5)
        out48.append(dict(mixture=name, regenerator_T_C=T2c, min_work_kJ=round(W, 2),
                          tier1_carnot_kJ=round(tier1, 1), tier2_single_effect_kJ=round(tier2, 1),
                          breakeven_tier2_pct=round(z2, 1), breakeven_tier1_pct=round(z1, 1),
                          breakeven_tier1_vs_two_effect_column_pct=round(z1_2eff, 1),
                          extrapolated=('tier1' if z1 > m['zmax'] else '') + (' tier2' if z2 > m['zmax'] else '')))
with open(OUT / 'minimum_heat_and_break_even.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out48[0].keys())); w.writeheader(); w.writerows(out48)

# ---- regeneration by reactive distillation
M_DMC = 90.08
q_ohno = {'Ohno 2021, Joback': 1.35 * M_DMC, 'Ohno 2021, Benson': 3.16 * M_DMC}
cases = {'2-cyanopyridine as designed': 435.0, 'reaction heat only': 104.0, **q_ohno}
out47 = []
integ = rows('costs/heat_after_integration.csv')
zs = np.array([float(r['feed_water_mol_pct']) for r in integ])
dmso = np.array([float(r['DMSO_kW_dTmin10']) for r in integ])
red = np.array([float(r['RED_kW_dTmin10']) for r in integ])
ideal = np.array([float(r['RED_ideal_regeneration_kW_dTmin10']) for r in integ])


def crossing(x, d):
    """first z (linear interpolation, as the paper's 6.0 and 22.7 mol%) where d changes sign from <= 0 to > 0"""
    for i in range(len(x) - 1):
        if d[i] <= 0 < d[i + 1]:
            return float(x[i] + (x[i + 1] - x[i]) * (-d[i]) / (d[i + 1] - d[i]))
    return float('nan')


tac = [r for r in rows('costs/tac_ethanol_thf.csv') if float(r['feed_water_mol_pct']) >= 1]   # 1, 2, 3, 5, ... as the column names say
zt = np.array([float(r['feed_water_mol_pct']) for r in tac])
tac_dmso = np.array([float(r['DMSO_kUSD_per_yr']) for r in tac])
tac_red = np.array([float(r['RED_kUSD_per_yr']) for r in tac])
job = [r for r in rows('costs/tac_by_job_1pct.csv') if r['mixture'] == 'Ethanol/THF' and r['job'] == 'Water removal'][0]
regen_energy_1pct = float(job['RED_heat_and_cooling'])        # kUS$/yr at 1 mol% water, proportional to water

for label, q in cases.items():
    row = dict(case=label, q_kJ_per_mol_water=round(q, 1),
               breakeven_water_removal_ethanol_THF_pct=round(breakeven(MIX['ethanol/THF'], q), 2),
               breakeven_water_removal_acetone_methanol_pct=round(breakeven(MIX['acetone/methanol'], q), 2))
    frac = (q - 104.0) / (435.0 - 104.0)
    red_q = ideal + frac * (red - ideal)
    row['breakeven_whole_flowsheet_heat_ethanol_THF_pct'] = round(crossing(zs, red_q - dmso), 1)
    saving = (1 - q / 435.0) * regen_energy_1pct * zt          # kUS$/yr
    d = tac_red - saving - tac_dmso
    row['TAC_RED_minus_DMSO_1_2_3_5_kUSD'] = ' / '.join(f'{v:+.0f}' for v in d[:4])
    row['breakeven_TAC_ethanol_THF_pct'] = round(crossing(zt, d), 1) if d[0] <= 0 else '<1 (RED dearer at 1 %)'
    out47.append(row)
with open(OUT / 'reactive_distillation_route.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out47[0].keys())); w.writeheader(); w.writerows(out47)

for r in out48:
    print(r)
print()
for r in out47:
    print(r)
