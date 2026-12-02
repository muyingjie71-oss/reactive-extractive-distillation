"""Total annual cost (TAC) of RED and of the DMSO process from the Aspen results, and the TAC at 0.5 mol% water.

The TAC by job at 1 mol% water used in the paper is in data/costs/tac_by_job_1pct.csv. This script recomputes it
from the Aspen results in data/aspen/ with the cost basis below and writes the two side by side. The recomputed
totals agree within 0.5 % and each job within 0.8 %. The TAC at 0.5 mol% is the TAC at 1 mol% plus the recomputed
change, job by job, so that the small differences of the recomputation cancel.

Cost basis (Methods and Supplementary Note 8):
  shells     US$17,640 D^1.066 H^0.802, H = 1.2 x 0.61 m x trays (Aspen stages less condenser and reboiler), D from
             an F-factor of 2.44 on the stage with the largest vapour load (vapour mass from the liquid of the stage
             above, ideal gas), at least 0.3 m
  exchangers US$7,296 A^0.65. Condensers U = 0.852, cooling water 30 -> 40 C (LMTD). Reboilers U = 0.568 at the steam
             temperature. Heaters and coolers 1/U = 1/h_process + 1/h_utility, h (kW/m2 K): liquid sensible 0.8,
             reactor effluent 0.4, vaporizing or condensing 0.5, gas fixed bed 0.12, steam and thermal oil 1.136,
             cooling water 1.704. Recovery exchanger (hot lean entrainer -> reboiler of the extractive column)
             U = 0.568, 10 K approach.
  utilities  steam 160 / 184 / 254 C at US$7.78 / 8.22 / 9.88 per GJ, each reboiler and heater on the level, at least
             10 K hotter, for which steam + annualized exchanger cost least. Thermal oil (370 -> 330 C) from a fired
             heater at US$7.6 per GJ, the heater after Douglas 1988 (Dowtherm, Fc = 1.33, M&S 1431, at least
             1e6 Btu/h). Cooling water US$0.354 per GJ. 8,000 h a year, capital over 3 years.
  catalyst   CeO2 7.7 kUS$/yr at 1 mol%, in proportion to the rate constant x holdup of the design (kv);
             Cs/SiO2 0.023 g h per mmol of picolinamide to the reactor, US$50 per kg, 1 year.
  reactor    a shell-and-tube exchanger sized for the heat (gas fixed bed / thermal oil). Its catalyst also halves at
             0.5 mol%, so a reactor sized for the catalyst would scale the same way.
  The decanter, pumps and vacuum systems are not costed (Methods).

Writes output/costs/tac_recomputed.csv.
"""
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA, OUT = ROOT / 'data', ROOT / 'output' / 'costs' / 'tac_recomputed.csv'
ASPEN = DATA / 'aspen'
RED_DIR = {'w1': ASPEN / 'red_ethanol_thf_1pct', 'w0p5': ASPEN / 'red_ethanol_thf_0.5pct'}
MW = dict(THF=72.107, ETHANOL=46.069, WATER=18.015, DMSO=78.133, ACETONE=58.08, METHANOL=32.042, CYPY=104.11,
          PICAM=122.127, ETPIC=151.165, NH3=17.031)
R = 8.314
HOURS, PAYBACK = 8000.0, 3.0
GJ = HOURS * 3600 / 1e6                       # GJ per kW-year
STEAM = {'LP': (160.0, 7.78), 'MP': (184.0, 8.22), 'HP': (254.0, 9.88)}
CW_IN, CW_OUT, CW_PRICE, OIL_PRICE = 30.0, 40.0, 0.354, 7.6
U_COND, U_REB = 0.852, 0.568
H = dict(liq=0.8, eff=0.4, vap=0.5, gasbed=0.12, steam=1.136, oil=1.136, cw=1.704)
MS, FC, QMIN = 1431.0, 1.33, 1.0
CEO2_1PCT, CS_PRICE, CS_CONTACT = 7.7, 50.0, 0.023


def rows(p):
    with open(p, newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))


def lmtd(d1, d2):
    assert d1 > 0 and d2 > 0, (d1, d2)
    return d1 if abs(d1 - d2) < 1e-6 else (d1 - d2) / math.log(d1 / d2)


def hx(area):
    return 7296.0 * area ** 0.65


def shell(D, n_stages):
    return 17640.0 * D ** 1.066 * (1.2 * 0.61 * (n_stages - 2)) ** 0.802


def diameter(prof, F=2.44, dmin=0.3):
    best = 0.0
    for j in range(1, len(prof)):
        p, above = prof[j], prof[j - 1]
        if p['V'] <= 0:
            continue
        s = sum(above['x'].values()) or 1.0
        M = sum(MW[c] * v for c, v in above['x'].items()) / s
        rho = p['P'] * 101325.0 * M / (R * 1000.0 * (p['T'] + 273.15))
        area = p['V'] / 3600.0 * M / (F * math.sqrt(rho))
        best = max(best, math.sqrt(4 * area / math.pi))
    return max(dmin, best)


def profiles(path, label):
    cols = {}
    for r in rows(path):
        if r['label'] == label:
            x = {k[2:]: float(v) for k, v in r.items() if k.startswith('x_') and v not in ('', None) and k[2:] in MW}
            cols.setdefault(r['column'], []).append(dict(T=float(r['T_C']), P=float(r['P_atm']), V=float(r['V_kmolh'] or 0), x=x))
    return cols


def duties(path, labels):
    return {(r['unit'], r['kind']): (float(r['duty_kW']), float(r['T_in_C'] or 0), float(r['T_out_C'] or 0))
            for r in rows(path) if r['label'] in labels}


def steam_level(Q, area_of):
    """cheapest level at least 10 K hotter by steam + annualized exchanger; area_of(T_steam) or None if too cold"""
    best = None
    for lev, (Ts, price) in STEAM.items():
        A = area_of(Ts)
        if A is None:
            continue
        cost = hx(A) / PAYBACK / 1e3 + Q * GJ * price / 1e3
        if best is None or cost < best[0]:
            best = (cost, lev, hx(A), Q * GJ * price / 1e3)
    return best[1:]


def reboiler(Q, T):
    return steam_level(Q, lambda Ts: Q / (U_REB * (Ts - T)) if Ts >= T + 10 - 1e-9 else None)


def heater(Q, Tin, Tout, hp):
    U = 1 / (1 / H[hp] + 1 / H['steam'])
    return steam_level(Q, lambda Ts: Q / (U * lmtd(Ts - Tin, Ts - Tout)) if Ts >= max(Tin, Tout) + 10 - 1e-9 else None)


def cooler(Q, Tin, Tout, hp):
    U = 1 / (1 / H[hp] + 1 / H['cw'])
    return hx(abs(Q) / (U * lmtd(Tin - CW_OUT, Tout - CW_IN))), abs(Q) * GJ * CW_PRICE / 1e3


def condenser(Q, T):
    return hx(abs(Q) / (U_COND * lmtd(T - CW_IN, T - CW_OUT))), abs(Q) * GJ * CW_PRICE / 1e3


def fired(Q):
    return MS / 280.0 * 5520.0 * (1.27 + FC) * max(QMIN, Q * 3412.14 / 1e6) ** 0.85


def column(prof, du, name, reb_q=None):
    """shell + condenser + reboiler of one column: (capital US$, energy kUS$/yr, hot utility kW, level)"""
    q_r, T_r, _ = du[(name, 'reboiler')]
    q_r = q_r if reb_q is None else reb_q
    lev, rcap, ren = reboiler(q_r, T_r)
    cap, en = shell(diameter(prof[name]), len(prof[name])) + rcap, ren
    q_c, T_c, _ = du[(name, 'condenser')]
    if abs(q_c) > 1e-6:
        c, e = condenser(q_c, T_c)
        cap, en = cap + c, en + e
    return cap, en, q_r, lev


def job(cap, en, cat, hot):
    return dict(equipment=cap / PAYBACK / 1e3, heat=en, catalyst=cat, hot=hot, total=cap / PAYBACK / 1e3 + en + cat)


def dmso_tac(pfile, dfile, label):
    """three-column DMSO process (EDC1, EDC2, ERC, lean-DMSO cooler COOLD), one recovery exchanger (10 K)"""
    prof, du = profiles(pfile, label), duties(dfile, (label,))
    qc, tci, tco = du[('COOLD', 'heater')]
    treb = du[('EDC1', 'reboiler')][1]
    qrec = abs(qc) * (tci - (treb + 10)) / (tci - tco)
    c1, e1, h1, _ = column(prof, du, 'EDC1', du[('EDC1', 'reboiler')][0] - qrec)
    c1 += hx(qrec / (U_REB * lmtd(tci - treb, 10.0)))
    c2, e2, h2, _ = column(prof, du, 'EDC2')
    c3, e3, h3, _ = column(prof, du, 'ERC')
    k, ke = cooler(abs(qc) - qrec, treb + 10, tco, 'liq')
    return {'First column': job(c1, e1, 0.0, h1), 'Alcohol column': job(c2, e2, 0.0, h2),
            'Water removal': job(c3 + k, e3 + ke, 0.0, h3)}


def red_tac(tag):
    pfile, dfile = RED_DIR[tag] / 'profiles.csv', RED_DIR[tag] / 'duties.csv'
    p2, p3 = profiles(pfile, 'part 2'), profiles(pfile, 'part 3')
    du = duties(dfile, ('part 2', 'part 3'))
    summ = json.loads((RED_DIR[tag] / 'summary.json').read_text(encoding='utf-8'))
    summ1 = json.loads((RED_DIR['w1'] / 'summary.json').read_text(encoding='utf-8'))
    rf = [r for r in rows(RED_DIR[tag] / 'streams.csv') if r['label'] == 'part 3' and r['stream'] == 'RF'][0]
    picam = float(rf['PICAM'])                                    # kmol/h of amide to the reactor
    qc, tci, tco = du[('COOL', 'heater')]
    treb = du[('ERDC', 'reboiler')][1]
    qrec = abs(qc) * (tci - (treb + 10)) / (tci - tco)
    c1, e1, h1, _ = column(p2, du, 'ERDC', du[('ERDC', 'reboiler')][0] - qrec)
    c1 += hx(qrec / (U_REB * lmtd(tci - treb, 10.0)))
    c2, e2, h2, _ = column(p2, du, 'SRC')
    k, ke = cooler(abs(qc) - qrec, treb + 10, tco, 'liq')
    cap3, en3, hot3 = 0.0, 0.0, 0.0
    for col in ('REGCOL', 'DRYCOL', 'WSTRIP'):
        c, e, h, _ = column(p3, du, col)
        cap3, en3, hot3 = cap3 + c, en3 + e, hot3 + h
    for u in ('DPRE', 'WPRE'):
        q, ti, to = du[(u, 'heater')]
        _, c, e = heater(q, ti, to, 'liq')
        cap3, en3, hot3 = cap3 + c, en3 + e, hot3 + q
    for u, hp in (('RCOOL', 'eff'), ('DCOOL', 'liq'), ('YCOND', 'vap'), ('WCOND', 'vap')):
        q, ti, to = du[(u, 'heater')]
        c, e = cooler(q, ti, to, hp)
        cap3, en3 = cap3 + c, en3 + e
    qv, tvi, tvo = du[('VAP', 'heater')]
    cap3 += hx(qv / (1 / (1 / H['vap'] + 1 / H['oil']) * lmtd(370 - tvo, 330 - tvi)))
    qr = du[('REACT', 'reactor')][0]
    cap3 += hx(qr / (1 / (1 / H['gasbed'] + 1 / H['oil']) * lmtd(370 - 310, 330 - 310)))
    en3 += (qv + qr) * GJ * OIL_PRICE / 1e3
    cap3 += fired(qv + qr)
    hot3 += qv + qr
    cs = CS_CONTACT * picam * 1e6 / 1e3 * CS_PRICE / 1e3        # kg x US$/kg -> kUS$/yr, life 1 year
    ceo2 = CEO2_1PCT * summ['kv'] / summ1['kv']
    return ({'First column': job(c1, e1, ceo2, h1), 'Alcohol column': job(c2 + k, e2 + ke, 0.0, h2),
             'Water removal': job(cap3, en3, cs, hot3)},
            dict(kv=summ['kv'], picam=picam, cs_kg=CS_CONTACT * picam * 1e3, qrec=qrec))


pub = {}
for r in rows(DATA / 'costs/tac_by_job_1pct.csv'):
    for proc in ('DMSO', 'RED'):
        pub[(r['mixture'], proc, r['job'])] = dict(equipment=float(r[proc + '_equipment']), heat=float(r[proc + '_heat_and_cooling']),
                                                   catalyst=float(r[proc + '_catalyst']), total=float(r[proc + '_total_kUSD_per_yr']),
                                                   hot=float(r[proc + '_hot_utility_kW']))
JOBS = ('First column', 'Alcohol column', 'Water removal')
out = []


def put(mixture, process, water, job_, quantity, value, note=''):
    out.append(dict(mixture=mixture, process=process, feed_water_mol_pct=water, job=job_, quantity=quantity,
                    value=round(value, 3) if isinstance(value, float) else value, note=note))


# recomputed TAC against the TAC of the paper at 1 mol% water
dm_et = dmso_tac(ASPEN / 'dmso_ethanol_thf_1pct' / 'profiles.csv', ASPEN / 'dmso_ethanol_thf_1pct' / 'duties.csv', 'PART 1b closed')
dm_ac = dmso_tac(ASPEN / 'dmso_acetone_methanol_1pct' / 'profiles.csv', ASPEN / 'dmso_acetone_methanol_1pct' / 'duties.csv',
                 'PART 1b closed')
red1, info1 = red_tac('w1')
worst = 0.0
for mix, proc, res in (('Ethanol/THF', 'DMSO', dm_et), ('Acetone/methanol', 'DMSO', dm_ac), ('Ethanol/THF', 'RED', red1)):
    tot_r = tot_p = 0.0
    for j in JOBS:
        p = pub[(mix, proc, j)]
        for q in ('equipment', 'heat', 'total'):
            put(mix, proc, 1, j, 'recomputed ' + q + ' kUS$/yr', res[j][q], 'paper %.1f' % p[q])
        put(mix, proc, 1, j, 'recomputed hot utility kW', res[j]['hot'], 'paper %.1f' % p['hot'])
        worst = max(worst, abs(res[j]['total'] / p['total'] - 1))
        tot_r += res[j]['total']; tot_p += p['total']
    put(mix, proc, 1, 'all', 'recomputed TAC kUS$/yr', tot_r, 'paper %.1f (%+.2f%%)' % (tot_p, 100 * (tot_r / tot_p - 1)))
    print(f'{mix:16s} {proc:4s} 1 %: recomputed {tot_r:7.1f}, paper {tot_p:7.1f} ({100 * (tot_r / tot_p - 1):+.2f} %), by job '
          + ', '.join(f'{res[j]["total"]:.1f}/{pub[(mix, proc, j)]["total"]:.1f}' for j in JOBS))
put('all', 'all', 1, 'all', 'largest deviation of a job, recomputed against the paper', 100 * worst, '%')
print(f'largest deviation of a job: {100 * worst:.2f} %')

# RED at 0.5 mol% water (the design for 1 mol%)
red05, info05 = red_tac('w0p5')
tot = 0.0
for j in JOBS:
    d = red05[j]['total'] - red1[j]['total']
    v = pub[('Ethanol/THF', 'RED', j)]['total'] + d
    tot += v
    put('Ethanol/THF', 'RED', 0.5, j, 'TAC kUS$/yr', v, '1 %% value + recomputed change %+.2f (equipment %+.2f, heat %+.2f, catalyst %+.2f)'
        % (d, red05[j]['equipment'] - red1[j]['equipment'], red05[j]['heat'] - red1[j]['heat'], red05[j]['catalyst'] - red1[j]['catalyst']))
    put('Ethanol/THF', 'RED', 0.5, j, 'hot utility kW', red05[j]['hot'], 'after one recovery exchanger (10 K)')
put('Ethanol/THF', 'RED', 0.5, 'all', 'TAC kUS$/yr', tot, '1 %% value (983.9) %+.1f' % (tot - 983.9))
put('Ethanol/THF', 'RED', 0.5, 'all', 'Cs/SiO2 kg', info05['cs_kg'], '1 %%: %.1f' % info1['cs_kg'])
put('Ethanol/THF', 'RED', 0.5, 'all', 'CeO2 kUS$/yr', red05['First column']['catalyst'], 'kv %.3f against %.3f at 1 %%' % (info05['kv'], info1['kv']))
print(f'RED at 0.5 %: {tot:.1f} kUS$/yr (' + ', '.join(f'{j} {pub[("Ethanol/THF", "RED", j)]["total"] + red05[j]["total"] - red1[j]["total"]:.1f}' for j in JOBS) + ')')

# the DMSO process at 0.5 mol% water
A11 = ASPEN / 'dmso_ethanol_thf_0.5pct'
if (A11 / 'profiles.csv').exists():
    dm05 = dmso_tac(A11 / 'profiles.csv', A11 / 'duties.csv', 'FINAL')
    tot = 0.0
    for j in JOBS:
        d = dm05[j]['total'] - dm_et[j]['total']
        v = pub[('Ethanol/THF', 'DMSO', j)]['total'] + d
        tot += v
        put('Ethanol/THF', 'DMSO', 0.5, j, 'TAC kUS$/yr', v, '1 %% value + recomputed change %+.2f' % d)
        put('Ethanol/THF', 'DMSO', 0.5, j, 'hot utility kW', dm05[j]['hot'], 'after one recovery exchanger (10 K)')
    put('Ethanol/THF', 'DMSO', 0.5, 'all', 'TAC kUS$/yr', tot, '1 %% value (983.8) %+.1f' % (tot - 983.8))
    print(f'DMSO at 0.5 %: {tot:.1f} kUS$/yr')
else:
    print('DMSO at 0.5 %: no Aspen results in', A11)

OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=['mixture', 'process', 'feed_water_mol_pct', 'job', 'quantity', 'value', 'note'], lineterminator='\n')
    w.writeheader()
    w.writerows(out)
print('written', OUT, len(out), 'rows')
