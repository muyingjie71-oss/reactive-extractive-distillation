"""Entrainer content needed to make the two organic components easy to distil.

For a mixture L/H and a heavy entrainer E at 101.325 kPa, x_req is the smallest liquid mole fraction of E at which
the relative volatility of L to H is at least the target for every L:H ratio.
"""
import math
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
import screening_tools as r
from rdkit import Chem
from chemicals import search_chemical
from thermo import VaporPressure

P = 101325.0
R_GAS = 8.314
RATIOS = [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999]

@lru_cache(None)
def psat(smi):
    """Vapour-pressure function. Database correlation if available, otherwise a Trouton-rule estimate from Tb."""
    try:
        cas = search_chemical("InChIKey=" + Chem.MolToInchiKey(Chem.MolFromSmiles(smi))).CASs
        vp = VaporPressure(CASRN=cas)
        if vp(350.0) and vp(450.0):
            return (lambda T, vp=vp: vp(T)), "database"
    except Exception:
        pass
    tb = r.tb_of(smi)[0]
    ds = 109.0 if Chem.MolFromSmiles(smi).HasSubstructMatch(Chem.MolFromSmarts("[OX2H]")) else 88.0
    return (lambda T, tb=tb, ds=ds: P * math.exp(ds * tb / R_GAS * (1.0 / tb - 1.0 / T))), "Trouton estimate"

def alpha(L, H, E, xE, ratio):
    xs = [(1 - xE) * ratio, (1 - xE) * (1 - ratio), xE]
    pl, ph, pe = psat(L)[0], psat(H)[0], psat(E)[0]
    def f(T):
        g = r.gammas(T, [L, H, E], xs)
        return xs[0] * g[0] * pl(T) + xs[1] * g[1] * ph(T) + xs[2] * g[2] * pe(T) - P
    T = brentq(f, 220.0, 700.0, xtol=1e-3)
    g = r.gammas(T, [L, H, E], xs)
    return g[0] * pl(T) / (g[1] * ph(T))

def alpha_min(L, H, E, xE):
    return min(alpha(L, H, E, xE, q) for q in RATIOS)

def x_required(B, C, E, target, x_hi=0.95):
    """First entrainer content on a 0.05 grid at which alpha_min reaches the target, refined by bisection.
    The grid scan handles entrainers whose alpha_min passes through a maximum."""
    L, H = (B, C) if alpha(B, C, E, 0.9, 0.5) >= 1.0 else (C, B)
    grid = [1e-6] + [round(0.05 * k, 2) for k in range(1, 20)]
    vals = []
    for x in grid:
        vals.append(alpha_min(L, H, E, x))
        if vals[-1] >= target:
            break
    a0, alast = vals[0], vals[-1]
    if a0 >= target:
        return 0.0, L, a0, max(vals)
    if alast < target:
        return float("nan"), L, a0, max(vals)
    lo, hi = grid[len(vals) - 2], grid[len(vals) - 1]
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if alpha_min(L, H, E, mid) >= target: hi = mid
        else: lo = mid
    return hi, L, a0, max(vals)
