"""Numbers for the industrial reactions of Fig. 2 and Extended Data Table 3 that do not come from our own designs.

Every input is a literature value or a stated assumption. Each output row gives the formula it comes from.

1. Acetylene in ethylene, selectivity (criterion 1). Urmes, Schweitzer, Cabiac and Schuurman, Catalysts 9, 180 (2019):
   0.05 wt% Pd/alpha-Al2O3, tail-end feed (0.6-1.0 % C2H2, 70 % C2H4, 4.3 % H2), 51 and 62 C, 1.26 bar. Their
   single-site Horiuti-Polanyi model (Table 5) gives
       -r_C2H2 = Ns k4 K1 K2 P_C2H2 P_H2 / D^2,   r_C2H6 = Ns k7 (K1/K5) P_C2H4 P_H2 / D^2
   with one denominator D for both, so the ratio of the two pseudo-first-order rate constants is
       S = (k4/k7) K2 K5,  k_i = k0_i exp(-E_i/RT).
   Required: 2 % to 1 ppm (Kley 2023) with at most 1 % of the ethylene lost (our target), S = ln(1-X)/ln(1-L).
2. Oxygen in boiler feedwater, break-even concentration (criterion 2): the oxygen content at which sodium sulfite
   costs as much per tonne of feedwater as the steam that a deaerator vents.
       deaerator:  v kg of steam vented per t of feedwater (0.5-2, Spirax Sarco), enthalpy above 15 C make-up water
                   h_v = 2.62 GJ/t (saturated steam at 1.2 bar, 2683 kJ/kg, minus 63 kJ/kg), steam US$7.78 per GJ
       sulfite:    8 kg of Na2SO3 per kg of O2 (Spirax Sarco, theory 7.88), US$308-622 per t (IMARC 2025),
                   plus the blowdown needed to purge the 9.0 kg of dissolved solids it adds per kg of O2
                   (8.88 kg Na2SO4 + 0.12 kg excess Na2SO3) at the boiler-water TDS limit: 2,000-3,500 ppm for a
                   shell boiler (Spirax Sarco, module 3.12), taken at 10 bar, and 2,000 ppm at 900 psig to 500 ppm
                   at 1,200 psig for a high-pressure water-tube boiler (Harrell, Steam System Survey Guide,
                   ORNL/TM-2001/263, 2002, Table 5). Blowdown loses h_f - 63 kJ/kg (IAPWS-IF97: 762.7 kJ/kg at
                   10 bar, 1229.8 at 63.1 bar and 1334.1 at 83.8 bar), of which up to 82 % can be recovered with a
                   flash vessel and a heat exchanger (Spirax Sarco, module 3.13), so 18-100 % is lost.
       c* (ppm by mass = g/t) = v h_v p / (cost of sulfite per g of O2)
3. Hydrogen sulfide scavengers, scale. GRI field test (SPE/EPA E&P Environmental Conference, Houston, 1995;
   OSTI 146216): 16 MMscfd with 19 ppmv H2S, total treating cost (capital recovery and operation) US$0.037-0.051
   per Mscf. Cost per kmol of H2S removed (to the 4 ppmv specification) and the sulfur load of the test. Kohl and
   Nielsen (1997, p. 1297): scavengers serve wells of less than 10 MMscfd with 10-1,000 ppm H2S.
4. Etherification of isobutene with methanol (MTBE), selectivity (criterion 1). Required: 99.9 % of the isobutene
   converted with at most 1 % of the linear butenes lost. Available, bounded from the batch tests of Vila et al.
   (Appl. Catal. A 117, L99 (1994), macroporous sulfonic resin, C4 cut with 40-55 wt% isobutene and 28-48 wt% linear
   butenes): at 51 C and methanol/isobutene ratios of 1.24-3.49 the molar ratio r of methyl sec-butyl ether (from
   the linear butenes) to MTBE is at most 0.012/26.49 (the two ethers have the same molar mass). With lambda the
   linear butenes per isobutene in the feed and X the isobutene converted, L = r X / lambda, and since
   -ln(1-X) >= X and -ln(1-L) <= L/(1-L), S >= (1 - r/lambda) lambda / r > lambda/r - 1 for any X, with
   lambda >= 28/55. MTBE approaches equilibrium while the ether keeps forming, so this is a lower bound.

Writes output/two_criteria/industrial_reactions.csv.
"""
import csv
import math
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / 'output' / 'two_criteria' / 'industrial_reactions.csv'
OUT.parent.mkdir(parents=True, exist_ok=True)
R = 8.314462618e-3            # kJ/(mol K)
rows = []


def put(key, value, unit, how, source):
    rows.append(dict(key=key, value=value, unit=unit, how=how, source=source))


# 1. acetylene ------------------------------------------------------------------------------------------------
k04, E4, k07, E7, K2, K5 = 1.4e8, 48.5, 3.6e9, 54.8, 107.0, 7.4
URMES = 'Urmes 2019, Catalysts 9, 180, Table 5 (Pd/alpha-Al2O3, single-site model)'
S_pd = {}
for tc in (51.0, 62.0):
    T = tc + 273.15
    s = (k04 * math.exp(-E4 / (R * T))) / (k07 * math.exp(-E7 / (R * T))) * K2 * K5
    S_pd[tc] = s
    put('acetylene_S_Pd_%dC' % tc, round(s, 1), '-', 'S = (k4/k7) K2 K5', URMES)
X = 1 - 1e-6 / 0.02
S_req = math.log(1 - X) / math.log(1 - 0.01)
put('acetylene_S_required', round(S_req, 1), '-', 'ln(1-X)/ln(1-L), 2% -> 1 ppm, L = 1%', 'Kley 2023 (2% -> 1 ppm); L = 1% our target')
for tc, s in S_pd.items():
    L = 1 - (1 - X) ** (1 / s)
    put('acetylene_ethylene_lost_Pd_%dC_pct' % tc, round(100 * L, 2), '%', 'L = 1 - (1-X)^(1/S)', URMES)

# 2. boiler feedwater -----------------------------------------------------------------------------------------
P_STEAM = 7.78                 # US$/GJ, low-pressure steam (Turton 2018, Methods)
H_VENT = (2683.0 - 63.0) / 1000.0          # GJ/t of vented steam above make-up water
VENT = (0.5, 2.0)                          # kg of steam per t of feedwater (Spirax Sarco)
SULFITE_DOSE, SOLIDS = 8.0, 2 * 142.04 / 31.998 + (8.0 - 2 * 126.04 / 31.998)   # kg per kg O2
PRICE = (0.308, 0.622)                     # US$/kg Na2SO3 (IMARC 2025: China, Germany)
# per case: (TDS, GJ/t lost per t of blowdown) for the cheapest end and for the dearest end
BOILERS = {'shell_10bar': ((3500e-6, 0.7627 - 0.063), (2000e-6, 0.7627 - 0.063)),
           'watertube_900_1200psig': ((2000e-6, 1.2298 - 0.063), (500e-6, 1.3341 - 0.063))}
LOST = (0.18, 1.0)                         # fraction of blowdown heat lost (82% recovered ... none)
vent_cost = [v * H_VENT * P_STEAM / 1000.0 for v in VENT]        # US$ per t feedwater
put('o2_deaerator_vent_cost', '%.4f-%.4f' % tuple(vent_cost), 'US$/t feedwater', 'v h_v p', 'Spirax Sarco (vent 0.5-2 kg/t); Turton 2018 (steam)')
put('o2_sulfite_solids_added', round(SOLIDS, 2), 'kg/kg O2', '2 Na2SO4/O2 + excess sulfite', 'stoichiometry')
for name, ((tds_c, dh_c), (tds_d, dh_d)) in BOILERS.items():
    lo = SULFITE_DOSE * PRICE[0] + SOLIDS / tds_c * dh_c / 1000.0 * LOST[0] * P_STEAM   # cheapest end
    hi = SULFITE_DOSE * PRICE[1] + SOLIDS / tds_d * dh_d / 1000.0 * LOST[1] * P_STEAM   # dearest end
    put('o2_sulfite_cost_%s' % name, '%.1f-%.1f' % (lo, hi), 'US$/kg O2', 'dose x price + blowdown kg x dh x lost x p', 'Spirax Sarco 2007; Harrell 2002; IMARC 2025; IAPWS-IF97')
    put('o2_sulfite_cost_%s_per_kmol' % name, '%.0f-%.0f' % (32.0 * lo, 32.0 * hi), 'US$/kmol O2', 'x 32 kg/kmol', '')
    c_lo, c_hi = vent_cost[0] / (hi / 1000.0), vent_cost[1] / (lo / 1000.0)
    put('o2_breakeven_%s' % name, '%.2f-%.1f' % (c_lo, c_hi), 'ppm (mg/kg)', 'vent cost per t / sulfite cost per g O2', 'this calculation')

# 3. hydrogen sulfide scavengers ------------------------------------------------------------------------------
SCF_PER_KMOL = 379.49 * 2.20462            # scf (60 F, 14.696 psia) per kmol
gas_kmol_d = 16e6 / SCF_PER_KMOL
h2s_kmol_d = gas_kmol_d * (19 - 4) * 1e-6   # removed to the 4 ppmv specification
cost_d = [c * 16e3 for c in (0.037, 0.051)]
put('h2s_gri_sulfur_load', round(gas_kmol_d * 19e-6 * 32.06, 1), 'kg S/day', '16 MMscfd x 19 ppmv', 'GRI 1995 (OSTI 146216)')
put('h2s_gri_cost_per_kmol', '%.0f-%.0f' % tuple(c / h2s_kmol_d for c in cost_d), 'US$/kmol H2S', 'US$0.037-0.051 per Mscf x 16,000 Mscf/d / kmol removed', 'GRI 1995 (OSTI 146216)')
load = [10e6 / SCF_PER_KMOL * ppm * 1e-6 * 32.06 for ppm in (10, 1000)]
put('h2s_kn_scavenger_range_load', '%.0f-%.0f' % tuple(load), 'kg S/day', '10 MMscfd x 10-1,000 ppm', 'Kohl and Nielsen 1997, p. 1297')

# 4. etherification --------------------------------------------------------------------------------------------
VILA = 'Vila 1994 (Appl. Catal. A 117, L99), Table 1'
S_req = math.log(1 - 0.999) / math.log(1 - 0.01)
put('mtbe_S_required_999_1pct', round(S_req, 1), '-', 'ln(1-X)/ln(1-L), X = 99.9 % of the isobutene, L = 1 % of the linear butenes', 'our target')
runs51 = [(0.97, 0.032, 23.34), (1.24, 0.0, 27.95), (1.50, 0.0, 28.59), (2.41, 0.0, 30.11), (3.02, 0.012, 26.49), (3.49, 0.013, 28.78)]
r_max = max(m / t for rr, m, t in runs51 if rr >= 1.2)
lam = (20 + 5 + 3) / 55.0
S_low = (1 - r_max / lam) * lam / r_max
put('mtbe_vila_51C_r_max', round(r_max, 6), 'mol/mol', 'largest methyl sec-butyl ether / MTBE at 51 C with methanol in excess (r 1.24-3.49)', VILA)
put('mtbe_vila_lambda_min', round(lam, 3), 'mol/mol', 'linear butenes per isobutene, least (28 wt% against 55 wt%)', VILA + ', section 2')
put('mtbe_vila_51C_S_lower_bound', round(S_low, 0), '-', 'S >= (1 - r/lambda) lambda/r for any isobutene conversion', VILA + ' + equation (1)')
r82 = (0.006, 0.023)
put('mtbe_vila_82C_r', '%.3f-%.3f' % r82, 'mol/mol', 'methyl sec-butyl ether / MTBE at 82 C', 'Vila 1994, Table 2')
put('mtbe_vila_82C_over_51C', '%.0f-%.0f' % (r82[0] / r_max, r82[1] / r_max), '-', 'ratio at 82 C over the largest at 51 C', 'Vila 1994')

with OUT.open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=['key', 'value', 'unit', 'how', 'source'], lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print('%-40s %-14s %s' % (r['key'], r['value'], r['unit']))
