"""Shared functions of the screen: names to SMILES, UNIFAC groups (DDBST assignment, or SMARTS fragmentation
where that fails), activity coefficients with modified UNIFAC (Dortmund), selectivity at infinite dilution, vapour
pressures, bubble points and boiling points, the liquid-liquid split test, the products of epoxide ring opening and a
check that UNIFAC has the interaction parameters of every pair of groups.
"""
import math
from functools import lru_cache
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from scipy.optimize import brentq
from chemicals import search_chemical
from chemicals.phase_change import Tb as Tb_lookup
from thermo import VaporPressure
from thermo.unifac import (UNIFAC, DOUFSG, DOUFIP2016, load_group_assignments_DDBST,
                           DDBST_MODIFIED_UNIFAC_assignments as DDBST)
from thermo.group_contribution.group_contribution_base import smarts_fragment_priority
from thermo.group_contribution import Joback

RDLogger.DisableLog("rdApp.*")
load_group_assignments_DDBST()
CATALOG = list(DOUFSG.values())
P_ATM = 101325.0

EPOXIDES = {"EO": "[*:1]CCO", "PO": "[*:1]CC(C)O", "glycidol": "[*:1]CC(O)CO"}
ACTIVE_H = Chem.MolFromSmarts("[O,N;!H0]")


def canon(smi):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smi))


@lru_cache(None)
def resolve(name):
    c = search_chemical(name)
    return c.CASs, canon(c.smiles)


@lru_cache(None)
def groups(smi):
    m = Chem.MolFromSmiles(smi)
    key = Chem.MolToInchiKey(m)
    g = DDBST.get(key)
    if g:
        return dict(g), "DDBST"
    counts, _, _, ok, status = smarts_fragment_priority(CATALOG, rdkitmol=m)
    if not ok:
        raise ValueError(f"UNIFAC fragmentation failed for {smi}: {status}")
    return dict(counts), "auto"


def gammas(T, smis, xs):
    m = UNIFAC.from_subgroups(T=T, xs=list(xs), chemgroups=[groups(s)[0] for s in smis], version=1,
                              interaction_data=DOUFIP2016, subgroups=DOUFSG)
    return m.gammas()


def s_inf(T, a, b, solvent):
    """Infinite-dilution selectivity of a/b in solvent, reported as >= 1."""
    eps = 1e-9
    g = gammas(T, [a, b, solvent], [eps, eps, 1 - 2 * eps])
    return max(g[0], g[1]) / min(g[0], g[1])


@lru_cache(None)
def psat_fn(cas):
    vp = VaporPressure(CASRN=cas)
    return lambda T: vp(T)


def bubble_T(cas, smis, xs, P=P_ATM):
    ps = [psat_fn(c) for c in cas]
    def f(T):
        g = gammas(T, smis, xs)
        return sum(x * gi * p(T) for x, gi, p in zip(xs, g, ps)) - P
    return brentq(f, 200.0, 650.0, xtol=1e-3)


def binary_vle(cas, smis, n=41):
    """Relative volatility of component 0 to 1 at 1 atm across composition."""
    xs = np.concatenate([[0.001, 0.01], np.linspace(0.05, 0.95, n - 4), [0.99, 0.999]])
    ps = [psat_fn(c) for c in cas]
    out = []
    for x in xs:
        T = bubble_T(cas, smis, [x, 1 - x])
        g = gammas(T, smis, [x, 1 - x])
        out.append((x, T, g[0] * ps[0](T) / (g[1] * ps[1](T))))
    return out


def splits(T, smis, n=60):
    """True if the binary is predicted to split into two liquids at T."""
    xs = np.linspace(0.005, 0.995, n)
    gmix = []
    for x in xs:
        g = gammas(T, smis, [x, 1 - x])
        gmix.append(x * math.log(x * g[0]) + (1 - x) * math.log((1 - x) * g[1]))
    d2 = np.diff(gmix, 2)
    return bool((d2 < 0).any())


def hard_pair(cas, smis):
    vle = binary_vle(cas, smis)
    alphas = np.array([a for _, _, a in vle])
    azeo = bool(((alphas - 1)[:-1] * (alphas - 1)[1:] < 0).any())
    a_min = float(np.min(np.where(alphas >= 1, alphas, 1 / alphas)))
    T_mid = vle[len(vle) // 2][1]
    het = splits(T_mid, smis)
    return dict(azeotrope=azeo, alpha_min=a_min, T_mid=T_mid, heterogeneous=het,
                hard=(azeo or a_min < 1.10) and not het)


def epoxide_products(x_smi):
    """Mono-adducts of the consumed component with each epoxide (ring opening at the CH2 end)."""
    m = Chem.MolFromSmiles(x_smi)
    out = {}
    for name, frag in EPOXIDES.items():
        rxn = AllChem.ReactionFromSmarts("[O,N;!H0:1]>>" + frag)
        prods = set()
        for p in rxn.RunReactants((m,)):
            pm = p[0]
            try:
                Chem.SanitizeMol(pm)
                prods.add(Chem.MolToSmiles(pm))
            except Exception:
                pass
        if prods:
            out[name] = sorted(prods)[0]
    return out


def has_active_h(smi):
    return Chem.MolFromSmiles(smi).HasSubstructMatch(ACTIVE_H)


@lru_cache(None)
def tb_of(smi, cas=None):
    if cas:
        t = Tb_lookup(cas)
        if t:
            return t, "lookup"
    try:
        key = Chem.MolToInchiKey(Chem.MolFromSmiles(smi))
        c = search_chemical("InChIKey=" + key)
        t = Tb_lookup(c.CASs)
        if t:
            return t, "lookup"
    except Exception:
        pass
    return Joback(smi).Tb(Joback(smi).counts), "Joback"


def params_ok(smis):
    """True if every pair of UNIFAC main groups among the molecules has interaction parameters."""
    mains = set()
    for s in smis:
        g, _ = groups(s)
        mains |= {DOUFSG[k].main_group_id for k in g}
    mains = sorted(mains)
    for i in mains:
        for j in mains:
            if i != j and j not in DOUFIP2016.get(i, {}):
                return False
    return True
