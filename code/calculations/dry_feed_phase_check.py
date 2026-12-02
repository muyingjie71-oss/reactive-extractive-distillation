"""Do dry feeds of the three mixtures whose water the screening sends to a decanter still split into two
liquid phases? Feeds with 1-3 mol% water of n-butanol/toluene, diisopropyl ether/isopropanol and benzene/n-propanol
(Methods, Supplementary Note 6).

Models: modified UNIFAC (Dortmund) with the public 2016 parameters and UNIFAC-LLE (Magnussen 1981), both as
implemented in the thermo package. Here UNIFAC-LLE, fitted to liquid-liquid data, is the second model in place of
modified UNIFAC 2.0, which the screening used.

Method: tangent-plane stability test of the feed at the decanter temperature (25 and 40 C), over organic ratios
r = x_alcohol / (x_alcohol + x_other) from 0.02 to 0.98, for water mole fractions 0.01, 0.02 and 0.03. Unstable
feeds are flashed to report the water-rich phase.
Also: binary heterogeneous azeotropes of water with each organic component at 1 atm (Dortmund model), and a
shortcut for the boil-up a heteroazeotropic dewatering column needs per mole of water.

Needs the thermo package (pip install thermo). Writes output/screening/dry_feed_phase_check.csv and three files
with the details.
"""
import csv, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, brentq
import thermo.unifac as U
from thermo.vapor_pressure import VaporPressure
from thermo.phase_change import EnthalpyVaporization

OUT = Path(__file__).resolve().parents[2] / 'output' / 'screening'; OUT.mkdir(parents=True, exist_ok=True)
P_ATM = 101325.0

# subgroup assignments: Dortmund (DOUFSG ids) and UNIFAC-LLE (LLEUFSG ids)
G = {
    'water':      dict(DO={16: 1},                LLE={17: 1},                cas='7732-18-5'),
    'benzene':    dict(DO={9: 6},                 LLE={9: 6},                 cas='71-43-2'),
    'toluene':    dict(DO={9: 5, 11: 1},          LLE={9: 5, 11: 1},          cas='108-88-3'),
    'n-propanol': dict(DO={1: 1, 2: 2, 14: 1},    LLE={1: 1, 2: 2, 14: 1},    cas='71-23-8'),
    'n-butanol':  dict(DO={1: 1, 2: 3, 14: 1},    LLE={1: 1, 2: 3, 14: 1},    cas='71-36-3'),
    'isopropanol':dict(DO={1: 2, 3: 1, 81: 1},    LLE={1: 2, 3: 1, 14: 1},    cas='67-63-0'),
    'DIPE':       dict(DO={1: 4, 3: 1, 26: 1},    LLE={1: 4, 3: 1, 29: 1},    cas='108-20-3'),
}
MODELS = {
    'Dortmund 2016': dict(key='DO', sg=U.DOUFSG, ip=U.DOUFIP2016, version=1),
    'UNIFAC-LLE':    dict(key='LLE', sg=U.LLEUFSG, ip=U.LLEUFIP, version=0),
}
SYSTEMS = [('n-butanol', 'toluene'), ('isopropanol', 'DIPE'), ('n-propanol', 'benzene')]   # (alcohol, other)


def make_model(mname, comps, T=298.15):
    m = MODELS[mname]
    chem = [G[c][m['key']] for c in comps]
    x0 = [1.0 / len(comps)] * len(comps)
    return U.UNIFAC.from_subgroups(T=T, xs=x0, chemgroups=chem, subgroups=m['sg'],
                                   interaction_data=m['ip'], version=m['version'])


def lngam(model, T, x):
    x = np.clip(np.asarray(x, float), 1e-14, None); x = x / x.sum()
    return np.array(model.to_T_xs(T, list(x)).lngammas())


def tpd_min(model, T, z):
    """minimum tangent-plane distance and the trial composition that reaches it"""
    z = np.asarray(z, float)
    d = np.log(z) + lngam(model, T, z)
    n = len(z)
    def f(u):
        w = np.exp(u - u.max()); w /= w.sum()
        return float(np.sum(w * (np.log(np.clip(w, 1e-300, None)) + lngam(model, T, w) - d)))
    starts = []
    for i in range(n):
        w = np.full(n, 0.01 / (n - 1)); w[i] = 0.99; starts.append(w)
    for i in range(n):
        w = z.copy(); w[i] *= 3; w /= w.sum(); starts.append(w)
    best = (np.inf, None)
    for w0 in starts:
        r = minimize(f, np.log(w0), method='BFGS', options=dict(gtol=1e-9, maxiter=400))
        if r.fun < best[0]:
            w = np.exp(r.x - r.x.max()); w /= w.sum(); best = (r.fun, w)
    return best


def lle_flash(model, T, z, w_trial, iters=400):
    """successive substitution with Rachford-Rice; returns (beta of phase II, xI, xII) or None"""
    z = np.asarray(z, float)
    xI, xII = z.copy(), np.asarray(w_trial, float)
    K = np.exp(lngam(model, T, xI) - lngam(model, T, xII))
    for _ in range(iters):
        g = lambda b: np.sum(z * (K - 1) / (1 + b * (K - 1)))
        lo, hi = 1 / (1 - K.max()) + 1e-12, 1 / (1 - K.min()) - 1e-12
        lo, hi = max(lo, 0.0), min(hi, 1.0)
        if g(lo) * g(hi) > 0:
            return None
        b = brentq(g, lo, hi, xtol=1e-14)
        xI = z / (1 + b * (K - 1)); xII = K * xI
        xI /= xI.sum(); xII /= xII.sum()
        Kn = np.exp(lngam(model, T, xI) - lngam(model, T, xII))
        if np.max(np.abs(Kn - K)) < 1e-10:
            K = Kn; break
        K = Kn
    if np.max(np.abs(xI - xII)) < 1e-4:
        return None
    return b, xI, xII


rows = []
for alc, oth in SYSTEMS:
    comps = [alc, oth, 'water']
    for mname in MODELS:
        model = make_model(mname, comps)
        for Tc in (25.0, 40.0):
            T = Tc + 273.15
            for xw in (0.01, 0.02, 0.03):
                for r in np.round(np.arange(0.02, 0.99, 0.04), 2):
                    z = np.array([r * (1 - xw), (1 - r) * (1 - xw), xw])
                    tpd, w = tpd_min(model, T, z)
                    split = tpd < -1e-8
                    frac_water_out = xw_org = np.nan
                    if split:
                        fl = lle_flash(model, T, z, w)
                        if fl is None:
                            split = False
                        else:
                            b, xI, xII = fl
                            # name the water-rich phase "aq"
                            if xII[2] > xI[2]:
                                beta_aq, aq, org = b, xII, xI
                            else:
                                beta_aq, aq, org = 1 - b, xI, xII
                            frac_water_out = beta_aq * aq[2] / xw
                            xw_org = org[2]
                    rows.append(dict(alcohol=alc, other=oth, model=mname, T_C=Tc, water_mol_frac=xw, r_alcohol=r,
                                     min_tpd=tpd, splits=split, water_removed_by_decanter=frac_water_out,
                                     water_in_organic_phase=xw_org))
        print(f'{alc}/{oth} {mname}: done', flush=True)

with open(OUT / 'dry_feed_phase_check_detail.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)

# summary: for each system/model/T/water, the range of r over which the feed splits
summ = []
for alc, oth in SYSTEMS:
    for mname in MODELS:
        for Tc in (25.0, 40.0):
            for xw in (0.01, 0.02, 0.03):
                sel = [r for r in rows if r['alcohol'] == alc and r['model'] == mname and r['T_C'] == Tc and r['water_mol_frac'] == xw]
                sp = [r['r_alcohol'] for r in sel if r['splits']]
                rem = [r['water_removed_by_decanter'] for r in sel if r['splits']]
                summ.append(dict(system=f'{alc}/{oth}', model=mname, T_C=Tc, water_mol_pct=round(100 * xw),
                                 n_ratios=len(sel), n_split=len(sp),
                                 split_ratio_range=(f'{min(sp):.2f}-{max(sp):.2f}' if sp else ''),
                                 max_water_removed=(f'{max(rem):.2f}' if rem else '')))
with open(OUT / 'dry_feed_phase_check.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(summ[0].keys())); wr.writeheader(); wr.writerows(summ)
for s in summ:
    print(s)

# ---- binary heterogeneous azeotropes with water at 1 atm (Dortmund) and dewatering shortcut
VP = {c: VaporPressure(CASRN=G[c]['cas']) for c in G}
HV = {c: EnthalpyVaporization(CASRN=G[c]['cas']) for c in G}
het = []
for org in ('benzene', 'toluene', 'DIPE', 'n-butanol', 'n-propanol', 'isopropanol'):
    comps = [org, 'water']
    model = make_model('Dortmund 2016', comps)
    def two_phase(T):
        tpd, w = tpd_min(model, T, np.array([0.5, 0.5]))
        if tpd > -1e-8:
            return None
        return lle_flash(model, T, np.array([0.5, 0.5]), w)
    def pbub(T, x):
        g = np.exp(lngam(model, T, x))
        return float(np.sum(x * g * np.array([VP[c](T) for c in comps])))
    res = dict(component=org)
    fl = two_phase(330.0)
    if fl is None:
        res.update(heterogeneous='no (one liquid phase at 57 C)')
    else:
        def resid(T):
            fl = two_phase(T)
            return pbub(T, fl[1]) - P_ATM
        try:
            Taz = brentq(resid, 300.0, 400.0, xtol=1e-3)
            b, xI, xII = two_phase(Taz)
            g = np.exp(lngam(model, Taz, xI))
            y = xI * g * np.array([VP[c](Taz) for c in comps]) / P_ATM
            dh = float(sum(y[i] * HV[comps[i]](Taz) for i in range(2))) / 1000.0
            res.update(heterogeneous='yes', T_az_C=round(Taz - 273.15, 1), y_water=round(float(y[1]), 3),
                       x_water_organic_phase=round(float(min(xI[1], xII[1])), 3),
                       x_water_aqueous_phase=round(float(max(xI[1], xII[1])), 3),
                       vapour_per_mol_water=round(1 / float(y[1]), 2),
                       overhead_heat_kJ_per_mol_water=round(dh / float(y[1]), 1))
        except Exception as e:
            res.update(heterogeneous=f'failed: {e}')
    het.append(res); print(res, flush=True)
with open(OUT / 'water_heteroazeotropes.csv', 'w', newline='') as f:
    keys = sorted({k for r in het for k in r}, key=lambda k: (k != 'component', k))
    wr = csv.DictWriter(f, fieldnames=keys, lineterminator='\n'); wr.writeheader(); wr.writerows(het)

# stripping term: water at infinite dilution in the dry organic pair at its bubble point, 1 atm
strip = []
for alc, oth in SYSTEMS:
    comps = [alc, oth, 'water']
    model = make_model('Dortmund 2016', comps)
    for r in (0.1, 0.3, 0.5, 0.7, 0.9):
        x = np.array([r, 1 - r, 1e-6]); x /= x.sum()
        Tb = brentq(lambda T: float(np.sum(x * np.exp(lngam(model, T, x)) * np.array([VP[c](T) for c in comps]))) - P_ATM, 300, 450)
        gw = math.exp(lngam(model, Tb, x)[2])
        Kw = gw * VP['water'](Tb) / P_ATM
        dh = float(r * HV[alc](Tb) + (1 - r) * HV[oth](Tb)) / 1000.0
        row = dict(system=f'{alc}/{oth}', r_alcohol=r, T_bubble_C=round(Tb - 273.15, 1), gamma_water_inf=round(gw, 2),
                   K_water=round(Kw, 2), dH_vap_bottoms_kJ_per_mol=round(dh, 1))
        for z in (0.01, 0.02, 0.03):
            row[f'strip_heat_kJ_per_mol_water_at_{round(100*z)}pct'] = round(dh * (1 - z) / (z * (Kw - 1)), 0) if Kw > 1 else 'K<1'
        strip.append(row); print(row, flush=True)
with open(OUT / 'dewatering_shortcut.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(strip[0].keys())); wr.writeheader(); wr.writerows(strip)
