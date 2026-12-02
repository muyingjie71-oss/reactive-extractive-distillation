"""Extended Data Table 3: acetylene in ethylene and the methanation of carbon oxides.

Acetylene: removing a fraction X = 1 - (1 ppm)/y_A of the acetylene while the acetylene that does not end up as
ethylene takes ethylene to ethane, L = (1 - sigma) y_A / y_E, gives the effective selectivity
S = ln(1 - X) / ln(1 - L) (equation (1) of the paper). The ethylene selectivities sigma are those of catalysts 1-1
and 2-2 in Table 2 of US 6797669.
Methanation: pressure-swing adsorption loses a fraction (1 - R) of the hydrogen whatever the impurity, that is
(1 - R) y_H2 / z per mole of impurity, and methanation consumes nu moles of hydrogen per mole of impurity, so it costs
less hydrogen below z* = (1 - R) y_H2 / nu (Kohl and Nielsen 1997, pp. 1082-1083, 1177, 1181 and Table 13-21;
UOP 2025).

Writes output/two_criteria/acetylene_and_methanation.csv.
"""
import csv
import math
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / 'output' / 'two_criteria' / 'acetylene_and_methanation.csv'

S = lambda X, L: math.log(1 - X) / math.log(1 - L)
out = []
put = lambda q, lo, hi, unit, how: out.append(dict(quantity=q, low=lo, high=hi, unit=unit, how=how))
yA, yA2, outlet = 0.0042, 0.02, 1e-6
put('required, 0.42% acetylene to 1 ppm, 1% of ethylene lost', round(S(1 - outlet / yA, 0.01), 1), '', '-', 'equation (1), US 6797669 test feed')
put('required, 2% acetylene to 1 ppm, 1% of ethylene lost', round(S(1 - outlet / yA2, 0.01), 1), '', '-', 'equation (1), Kohl 1997 p. 1180 (up to about 2%)')
for name, sigma in (('palladium alone, catalyst 1-1', 0.015), ('palladium-silver, catalyst 2-2', 0.642)):
    vals = [S(1 - outlet / yA, (1 - sigma) * yA / yE) for yE in (0.30, 0.50)]
    put('effective selectivity, ' + name + ', ethylene 30-50%', round(min(vals), 1), round(max(vals), 1), '-',
        'ethylene selectivity %.1f%% (US 6797669 Table 2)' % (100 * sigma))
z = [(1 - R) * yH / nu for R in (0.762, 0.91) for yH in (0.75, 0.80) for nu in (3, 4)]
put('methanation break-even against pressure-swing adsorption', round(100 * min(z), 3), round(100 * max(z), 3), 'mol%',
    'z* = (1 - R) y_H2 / nu, R 0.762 (Kohl 1997) to 0.91 (UOP 2025), y_H2 0.75-0.80, nu 3 (CO) to 4 (CO2)')
put('hydrogen lost by pressure-swing adsorption', round(100 * (1 - 0.91), 1), round(100 * (1 - 0.762), 1), '%', '1 - R')
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator='\n'); w.writeheader(); w.writerows(out)
for r in out:
    print(r)
