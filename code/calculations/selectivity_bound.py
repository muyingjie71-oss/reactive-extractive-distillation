"""Lower bound on the selectivity of 2-cyanopyridine for water over methanol (Methods, Supplementary Note 4).

Data of Honda et al., ChemSusChem 6, 1341 (2013): Table 1, entries 1 and 10, and the text on pp. 1341-1342.
Both reactions are first order in the component they consume and share the reagent and the catalyst, so
    dn_M / dn_W = (n_M / n_W) / S
with M methanol, W water and S the selectivity. In the carbonate synthesis water forms gradually and the hydration
keeps it low. Two facts bound the water: n_W <= n_DMC, and while dimethyl carbonate (DMC) is still forming,
n_DMC n_W / n_M^2 < K, with K from entry 10 (no nitrile, DMC stops at 0.32 %). So n_W^2 <= K n_M^2, and
n_M / n_W >= 1/sqrt(K) at every moment. The methyl picolinate formed is then at least (1/sqrt(K)) / S times the
water taken up, and S >= n_amide / (sqrt(K) n_side). The worst case for the nitrile counts all the methyl
picolinate reported in the text, 1.2 mmol.

Prints the bound.
"""
import math

MEOH0, NITRILE0 = 100.0, 50.0                 # mmol charged, entry 1
AMIDE_YIELD = 0.946                           # picolinamide on the nitrile, entry 1
DMC_EQ_YIELD = 0.0032                         # DMC on methanol without the nitrile, entry 10 (2 methanol per DMC)
MP_TEXT, MP_TABLE = 1.2, 0.0118 * NITRILE0    # methyl picolinate, mmol: 1.2 in the text, 1.18 % of the nitrile in Table 1

n_amide = AMIDE_YIELD * NITRILE0              # water taken up, mmol
dmc_eq = DMC_EQ_YIELD * MEOH0 / 2             # DMC, and water, at equilibrium without the nitrile, mmol
K = dmc_eq * dmc_eq / (MEOH0 - 2 * dmc_eq) ** 2
R_min = 1 / math.sqrt(K)
print(f'water taken up {n_amide:.1f} mmol; equilibrium without the nitrile: DMC = water = {dmc_eq:.2f} mmol, K = {K:.3e}')
print(f'methanol/water at least {R_min:.0f} at every moment (water <= {100 / R_min:.3f} % of the methanol)')
for label, n_side in (('methyl picolinate 1.2 mmol (text)', MP_TEXT), ('methyl picolinate 0.59 mmol (table)', MP_TABLE)):
    print(f'S >= {R_min:.0f} x {n_amide:.1f} / {n_side:.2f} = {R_min * n_amide / n_side:,.0f}   [{label}]')

# without the equilibrium argument: water <= 1 mmol (DMC and amide agree within 2 % of 50 mmol)
w_max = 1.0
integral = (MEOH0 ** 2 - (MEOH0 * 0.1) ** 2) / 4 / w_max   # methanol falls from 100 to 10 mmol, dn_amide = -dn_M / 2
print(f'without the equilibrium argument (water <= {w_max} mmol): S >= {integral / MP_TEXT:,.0f}')
