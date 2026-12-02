"""Screen of the amides of 41 nitriles, and of 87 conventional entrainers, as entrainers for the 40 mixtures
(Fig. 5, Extended Data Figs. 4 and 5).

An entrainer is good enough when, for every UNIFAC model that has parameters for it (modified UNIFAC (Dortmund)
with the 2016 parameters, and modified UNIFAC 2.0), it
  (a) boils at least 30 K above the heavier organic component,
  (b) forms no second liquid phase with either organic component at the temperature of the mixture,
  (c) raises the smallest relative volatility of the two organic components, over all entrainer-free ratios at
      101.325 kPa, to 1.5 at an entrainer mole fraction x_req of at most 0.7, and
  (d) stays dissolved there: x_E gamma_E stays below the ideal solubility at the bubble temperature of every
      entrainer-free ratio.
Optimal extractive designs run at x_E 0.5-0.7 with relative volatilities of 1.5-2.5 (Cignitti et al., Chem. Eng.
Trans. 69, 223 (2018)), and patents use 65-70 % solvent (US 8551297). The selectivity at infinite dilution serves
only as a loose prescreen (at least 1.05).

Steps, in this order (each reads the results of the steps before it):
  python screen_amides.py prescreen                 rules (a) and (b) and the prescreen
  python screen_amides.py amount do2016             x_req of every amide with each model
  python screen_amides.py amount mu2
  python screen_amides.py conventional do2016       the same for the 87 conventional entrainers
  python screen_amides.py conventional mu2
  python screen_amides.py best_conventional         best conventional entrainer of each mixture
  python screen_amides.py best_conventional both    the same, among those both models can score
  python screen_amides.py final                     rule (d) and the two result tables
Inputs come from data/screening/ and results go to output/screening/. The amount and conventional steps add to
the files already there, so start from an empty output/screening/. make_screening.py in the main folder runs all
steps, four at a time where it can.
"""
import sys
import math
import os
CMD = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DATA, OUT = f"{ROOT}/data/screening", f"{ROOT}/output/screening"
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import thermo.unifac as u
from thermo.unifac import UNIFAC
import screening_tools as r

u.load_unifac_ip()
DO_GAMMAS = r.gammas
X_CAP, TARGET, S_PRE = 0.7, 1.5, 1.05


def gammas_mu2(T, smis, xs):
    m = UNIFAC.from_subgroups(T=T, xs=list(xs), chemgroups=[r.groups(s)[0] for s in smis], version=1,
                              interaction_data=u.DOUF2IP, subgroups=u.DOUFSG)
    return m.gammas()


MODELS = {"do2016": DO_GAMMAS, "mu2": gammas_mu2}


def istrue(v):
    return isinstance(v, (bool, np.bool_)) and bool(v) or (isinstance(v, str) and v == "True")


def tb(s):
    try:
        return r.tb_of(s)[0]
    except Exception:
        return None


def s_inf(g, T, a, b, e):
    eps = 1e-9
    x = g(T, [a, b, e], [eps, eps, 1 - 2 * eps])
    return max(x[0], x[1]) / min(x[0], x[1])


def splits(g, T, smis, n=40):
    xs = np.linspace(0.005, 0.995, n)
    gm = []
    for x in xs:
        y = g(T, smis, [x, 1 - x])
        gm.append(x * math.log(x * y[0]) + (1 - x) * math.log((1 - x) * y[1]))
    return bool((np.diff(gm, 2) < 0).any())


def can_score(model, smis):
    try:
        if model == "do2016" and not r.params_ok(smis):
            return False
        for s in smis:
            r.groups(s)
        return True
    except Exception:
        return False


def prescreen():
    R = pd.read_csv(f"{DATA}/reaction_routes.csv")
    R = R[R.usable]
    pairs = R.drop_duplicates(["pair", "product"])[["pair", "group", "has_alcohol", "published_RED", "T_K", "B", "C", "product"]]
    S = pd.read_csv(f"{DATA}/organic_pairs.csv").set_index("pair")
    rows = []
    for t in pairs.itertuples(index=False):
        sb, sc = S.loc[t.pair, "B_smi"], S.loc[t.pair, "C_smi"]
        tbp = max(tb(sb) or 0, tb(sc) or 0)
        tpr = tb(t.product)
        d = dict(pair=t.pair, group=t.group, has_alcohol=t.has_alcohol, published_RED=t.published_RED, T_K=t.T_K,
                 B=t.B, C=t.C, B_smi=sb, C_smi=sc, product=t.product, Tb_product=tpr, Tb_pair_max=tbp,
                 heavy=tpr is not None and tpr >= tbp + 30)
        for m, g in MODELS.items():
            ok = can_score(m, [sb, sc, t.product])
            S_, mis = None, None
            if ok:
                try:
                    S_ = s_inf(g, float(t.T_K), sb, sc, t.product)
                    if not np.isfinite(S_) or S_ > 1e4:
                        S_ = None
                    mis = not (splits(g, float(t.T_K), [t.product, sb]) or splits(g, float(t.T_K), [t.product, sc]))
                except Exception:
                    S_, mis = None, None
            d[f"S_{m}"], d[f"miscible_{m}"] = S_, mis
        rows.append(d)
    D = pd.DataFrame(rows)
    sc = [c for c in ("S_do2016", "S_mu2")]
    D["models_scoring"] = [", ".join(m for m in MODELS if pd.notna(getattr(t, f"S_{m}"))) for t in D.itertuples(index=False)]
    D["scored"] = D.models_scoring != ""
    D["miscible"] = [t.scored and all(getattr(t, f"miscible_{m}") is True for m in MODELS if pd.notna(getattr(t, f"S_{m}")))
                     for t in D.itertuples(index=False)]
    D["S_min_scoring"] = D[sc].min(axis=1, skipna=True)
    D["to_xreq"] = D.scored & D.heavy & D.miscible & (D.S_min_scoring >= S_PRE)
    D.to_csv(f"{OUT}/prescreen.csv", index=False)
    for grp in ("main", "borderline"):
        g = D[D.group == grp]
        print(grp, "| pair-products:", len(g), "| scored:", int(g.scored.sum()), "| heavy:", int((g.scored & g.heavy).sum()),
              "| miscible:", int((g.scored & g.heavy & g.miscible).sum()), "| S >= %.2f (to x_req):" % S_PRE, int(g.to_xreq.sum()),
              "| systems with any:", g[g.to_xreq].pair.nunique())


def xreq(model):
    import entrainer_amount as ea
    r.gammas = MODELS[model]
    D = pd.read_csv(f"{OUT}/prescreen.csv")
    D = D[D.to_xreq & D[f"S_{model}"].notna()]
    out = f"{OUT}/amide_amount_{model}.csv"
    done = set()
    if os.path.exists(out):
        done = {(a, b) for a, b in pd.read_csv(out)[["pair", "product"]].itertuples(index=False)}
    first = not os.path.exists(out)
    for i, t in enumerate(D.itertuples(index=False)):
        if (t.pair, t.product) in done:
            continue
        try:
            x, L, a0, amax = ea.x_required(t.B_smi, t.C_smi, t.product, TARGET, x_hi=X_CAP)
            err = ""
        except Exception as e:
            x, L, a0, amax, err = float("nan"), "", float("nan"), float("nan"), str(e)[:80]
        row = pd.DataFrame([dict(pair=t.pair, product=t.product, model=model, x_req=x, light=L, alpha0=a0, alpha_max_scanned=amax, error=err)])
        row.to_csv(out, mode="a", header=first, index=False)
        first = False
        print(model, i + 1, "/", len(D), t.pair, t.product, x, flush=True)


def conv(model, part=0, nparts=1):
    """Same rules for the 87 conventional solvents, on every system that has a route."""
    import entrainer_amount as ea
    from conventional_entrainers import LIB
    r.gammas = MODELS[model]
    g = MODELS[model]
    P = pd.read_csv(f"{OUT}/prescreen.csv").drop_duplicates("pair").iloc[part::nparts]
    out = f"{OUT}/conventional_{model}.csv"
    done = set()
    if os.path.exists(out):
        done = {(a, b) for a, b in pd.read_csv(out)[["pair", "solvent"]].itertuples(index=False)}
    first = not os.path.exists(out)
    for t in P.itertuples(index=False):
        for name, smi in LIB.items():
            if (t.pair, name) in done:
                continue
            d = dict(pair=t.pair, solvent=name, smiles=smi, model=model, note="")
            tbs = tb(smi)
            d["heavy"] = tbs is not None and tbs >= t.Tb_pair_max + 30
            d["scored"] = can_score(model, [t.B_smi, t.C_smi, smi])
            d["S_inf"] = d["miscible"] = d["x_req"] = None
            if d["scored"] and d["heavy"]:
                try:
                    S_ = s_inf(g, float(t.T_K), t.B_smi, t.C_smi, smi)
                    d["S_inf"] = S_ if np.isfinite(S_) and S_ < 1e4 else None
                    d["miscible"] = not (splits(g, float(t.T_K), [smi, t.B_smi]) or splits(g, float(t.T_K), [smi, t.C_smi]))
                    if d["S_inf"] is not None and d["S_inf"] >= S_PRE and d["miscible"]:
                        d["x_req"] = ea.x_required(t.B_smi, t.C_smi, smi, TARGET)[0]
                except Exception as e:
                    d["note"] = str(e)[:60]
            pd.DataFrame([d]).to_csv(out, mode="a", header=first, index=False)
            first = False
        print(model, "done", t.pair, flush=True)


def conv_best(part=0, nparts=1, both=0):
    """Best conventional solvent per system under the same rules, found exactly without computing every x_req.
    All candidates (heavy, miscible, S-infinity >= 1.05 in every model that can score them) are scanned together on
    the x_required grid (0.05 steps). At grid point x_k, a candidate whose alpha_min first reaches 1.5 is refined by
    the same 10-step bisection. Any candidate not yet reached needs more than x_k, so the lowest refined value among
    those reached is the exact minimum. The first such solvent that also stays dissolved is the best conventional
    solvent. The scan stops at 0.7. Rows already computed by `conv` are reused."""
    import entrainer_amount as ea
    from conventional_entrainers import LIB
    get = melting_table()
    P = pd.read_csv(f"{OUT}/prescreen.csv").drop_duplicates("pair").iloc[part::nparts]
    cache = {}
    for m in MODELS:
        f = f"{OUT}/conventional_{m}.csv"
        if os.path.exists(f):
            for t in pd.read_csv(f).itertuples(index=False):
                cache[(t.pair, t.solvent, m)] = t
    out = f"{OUT}/best_conventional{'_both_models' if both else ''}.csv"
    done = set(pd.read_csv(out).pair) if os.path.exists(out) else set()
    grid = [1e-6] + [round(0.05 * k, 2) for k in range(1, 15)]
    for t in P.itertuples(index=False):
        if t.pair in done:
            continue
        B, C, T = t.B_smi, t.C_smi, float(t.T_K)
        cand = {}
        for name, smi in LIB.items():
            tbs = tb(smi)
            if tbs is None or tbs < t.Tb_pair_max + 30:
                continue
            ms, ok = [], True
            for m, g in MODELS.items():
                if not can_score(m, [B, C, smi]):
                    continue
                c = cache.get((t.pair, name, m))
                if c is not None and c.scored and c.heavy:
                    S_, mis = c.S_inf, c.miscible
                else:
                    try:
                        S_ = s_inf(g, T, B, C, smi)
                        S_ = S_ if np.isfinite(S_) and S_ < 1e4 else np.nan
                        mis = not (splits(g, T, [smi, B]) or splits(g, T, [smi, C]))
                    except Exception:
                        S_, mis = np.nan, False
                if not (pd.notna(S_) and S_ >= S_PRE and istrue(mis)):
                    ok = False
                    break
                ms.append(m)
            if ok and ms and (not both or len(ms) == len(MODELS)):
                cand[name] = dict(smi=smi, models=ms, v={})
                for m in ms:
                    c = cache.get((t.pair, name, m))
                    if c is not None and c.scored and c.heavy and istrue(c.miscible) and pd.notna(c.S_inf) and c.S_inf >= S_PRE:
                        cand[name]["v"][m] = c.x_req if (pd.notna(c.x_req) and c.x_req <= X_CAP) else np.inf
        LH = {}
        best = None
        n0 = len(cand)
        for k, x in enumerate(grid):
            for name in [n for n, d in cand.items() if any(np.isinf(val) for val in d["v"].values())]:
                cand.pop(name)
            if not cand:
                break
            for name, d in cand.items():
                for m in d["models"]:
                    if m in d["v"]:
                        continue
                    r.gammas = MODELS[m]
                    if (name, m) not in LH:
                        LH[(name, m)] = (B, C) if ea.alpha(B, C, d["smi"], 0.9, 0.5) >= 1.0 else (C, B)
                    L, H = LH[(name, m)]
                    if ea.alpha_min(L, H, d["smi"], x) >= TARGET:
                        if k == 0:
                            d["v"][m] = 0.0
                            continue
                        lo, hi = grid[k - 1], x
                        for _ in range(10):
                            mid = 0.5 * (lo + hi)
                            if ea.alpha_min(L, H, d["smi"], mid) >= TARGET:
                                hi = mid
                            else:
                                lo = mid
                        d["v"][m] = hi
            reached = sorted([(max(d["v"].values()), name) for name, d in cand.items()
                              if len(d["v"]) == len(d["models"]) and max(d["v"].values()) <= x])
            for xw, name in reached:
                d = cand.pop(name)
                v = check_solid(ea, d["models"], B, C, d["smi"], d["v"], get)
                if v[0] == "yes":
                    best = dict(pair=t.pair, best_conventional=name, smiles=d["smi"], x_worse=xw, models=", ".join(d["models"]),
                                x_by_model="; ".join(f"{m}={d['v'][m]:.3f}" for m in d["models"]), sle_margin=v[1], Tm_source=v[6])
                    break
            if best is not None:
                break
        if best is None:
            best = dict(pair=t.pair, best_conventional=None, smiles=None, x_worse=np.nan, models=None, x_by_model=None, sle_margin=None, Tm_source=None)
        best["candidates"] = n0
        pd.DataFrame([best]).to_csv(out, mode="a", header=not os.path.exists(out), index=False)
        print("best conventional", t.pair, best["best_conventional"], best["x_worse"], flush=True)


def sle_margin(ea, B, C, E, xE, Tm_, H):
    """Solid-liquid check at entrainer content xE for every solvent-free L:H ratio at the bubble point (101.325 kPa).
    Crystallization starts when x_E * gamma_E exceeds exp(-dHfus/R (1/T - 1/Tm)) (Prausnitz, neglecting dCp).
    Returns the smallest ratio of that limit to x_E * gamma_E (>= 1 means the entrainer stays dissolved),
    the same with gamma_E = 1 (ideal solubility), and the coldest bubble temperature."""
    from scipy.optimize import brentq
    worst, worst_id, Tmin = np.inf, np.inf, np.inf
    ps = [ea.psat(s_)[0] for s_ in (B, C, E)]
    for q in ea.RATIOS:
        xs = [(1 - xE) * q, (1 - xE) * (1 - q), xE]
        f = lambda T: sum(x * gg * p(T) for x, gg, p in zip(xs, r.gammas(T, [B, C, E], xs), ps)) - 101325.0
        T = brentq(f, 220.0, 700.0, xtol=1e-3)
        Tmin = min(Tmin, T)
        if T >= Tm_:
            continue
        lim = math.exp(-H / 8.314 * (1 / T - 1 / Tm_))
        worst = min(worst, lim / (xE * r.gammas(T, [B, C, E], xs)[2]))
        worst_id = min(worst_id, lim / xE)
    return worst, worst_id, Tmin


def check_solid(ea, models, B, C, E, x_by_model, get):
    """Run the solid-liquid check for every scoring model. Returns (verdict, margin, margin_ideal, Tmin, Tm, Hfus, source)."""
    a, b, src = get(E)
    if a is None:
        return "Tm unknown", None, None, None, None, None, src
    H = b if b else 56.5 * a          # Walden's rule when the enthalpy of fusion is missing
    ms, mi, tl = [], [], []
    for m in models:
        r.gammas = MODELS[m]
        w, wi, T = sle_margin(ea, B, C, E, max(x_by_model[m], 1e-6), a, H)
        ms.append(w); mi.append(wi); tl.append(T)
    w = min(ms)
    return ("yes" if w >= 1 else "no"), w, min(mi), min(tl), a, H, src + ("" if b else ", Hfus by Walden's rule")


def melting_table():
    from rdkit import Chem
    from chemicals import search_chemical, Tm, Hfus
    M = pd.read_csv(f"{DATA}/melting_points.csv").set_index("product")
    man = pd.read_csv(f"{DATA}/melting_points_extra.csv").set_index("product") if os.path.exists(f"{DATA}/melting_points_extra.csv") else None
    def get(p):
        if man is not None and p in man.index:
            return float(man.loc[p, "Tm"]), (float(man.loc[p, "Hfus"]) if pd.notna(man.loc[p, "Hfus"]) else None), "manual: " + str(man.loc[p, "source"])
        if p in M.index and pd.notna(M.loc[p, "Tm"]):
            return float(M.loc[p, "Tm"]), (float(M.loc[p, "Hfus"]) if pd.notna(M.loc[p, "Hfus"]) else None), "point 1 table"
        try:
            c = search_chemical("InChIKey=" + Chem.MolToInchiKey(Chem.MolFromSmiles(p)))
            t, h = Tm(c.CASs), Hfus(c.CASs)
            if t:
                return float(t), (float(h) if h else None), "chemicals database"
        except Exception:
            pass
        if p == "O=C(O)C=CC(=O)O":
            return 408.15, None, "maleic acid, Tm 135 C"
        return None, None, "unknown"
    return get


def final():
    import entrainer_amount as ea
    get = melting_table()
    D = pd.read_csv(f"{OUT}/prescreen.csv")
    for m in MODELS:
        X = pd.read_csv(f"{OUT}/amide_amount_{m}.csv")[["pair", "product", "x_req", "alpha_max_scanned"]]
        X.columns = ["pair", "product", f"x_{m}", f"amax_{m}"]
        D = D.merge(X, on=["pair", "product"], how="left")
    sm = lambda t: [m for m in MODELS if pd.notna(getattr(t, f"S_{m}"))]
    D["x_worse"] = [max(getattr(t, f"x_{m}") for m in sm(t)) if t.to_xreq and all(pd.notna(getattr(t, f"x_{m}")) for m in sm(t)) else np.nan
                    for t in D.itertuples(index=False)]
    D["reaches"] = D.x_worse <= X_CAP
    cols = ["soluble", "sle_margin", "sle_margin_ideal", "T_bubble_min", "Tm", "Hfus_used", "Tm_source"]
    res = []
    for t in D.itertuples(index=False):
        if not t.reaches:
            res.append((None,) * 7)
            continue
        res.append(check_solid(ea, sm(t), t.B_smi, t.C_smi, t.product, {m: getattr(t, f"x_{m}") for m in sm(t)}, get))
    for k, c in enumerate(cols):
        D[c] = [x[k] for x in res]
    D["good_enough"] = D.reaches & (D.soluble == "yes")
    D["one_model_only"] = D.models_scoring.fillna("").str.count(",") == 0
    R = pd.read_csv(f"{DATA}/reaction_routes.csv")
    R = R[R.usable].drop_duplicates(["pair", "product"])[["pair", "product", "reaction_class", "reagent_name", "tier"]]
    D = D.merge(R, on=["pair", "product"], how="left")
    D.to_csv(f"{OUT}/amide_mixture_pairs.csv", index=False)
    # conventional solvents, same rules (from conv_best)
    CB = pd.read_csv(f"{OUT}/best_conventional.csv").drop_duplicates("pair").set_index("pair")
    best_c = {p_: (t.best_conventional, t.x_worse, str(t.models).count(",") == 0) for p_, t in CB.iterrows() if pd.notna(t.best_conventional)}
    CB2 = pd.read_csv(f"{OUT}/best_conventional_both_models.csv").drop_duplicates("pair").set_index("pair")
    best_c2 = {p_: (t.best_conventional, t.x_worse) for p_, t in CB2.iterrows() if pd.notna(t.best_conventional)}
    rows = []
    for (pair, grp), g in D.groupby(["pair", "group"]):
        ge = g[g.good_enough].sort_values("x_worse")
        b = ge.iloc[0] if len(ge) else None
        bc = best_c.get(pair)
        ge2 = g[g.good_enough & ~g.one_model_only].sort_values("x_worse")
        b2 = ge2.iloc[0] if len(ge2) else None
        bc2 = best_c2.get(pair)
        rows.append(dict(pair=pair, group=grp, has_alcohol=g.has_alcohol.iloc[0], published_RED=g.published_RED.iloc[0],
                         products_checked=len(g), reach_1p5=int(g.reaches.sum()), good_enough=int(g.good_enough.sum()),
                         good_enough_both_models=int((g.good_enough & ~g.one_model_only).sum()),
                         good_enough_bulk=int((g.good_enough & (g.tier == "bulk")).sum()),
                         tm_unknown=int((g.soluble == "Tm unknown").sum()),
                         best_product=None if b is None else str(b.reagent_name) + " -> " + b["product"],
                         best_product_class=None if b is None else b.reaction_class, best_product_tier=None if b is None else b.tier,
                         best_product_x=None if b is None else b.x_worse, best_product_one_model=None if b is None else bool(b.one_model_only),
                         best_conventional=None if bc is None else bc[0], best_conventional_x=None if bc is None else bc[1],
                         best_conventional_one_model=None if bc is None else bc[2],
                         ratio=None if (b is None or bc is None) else b.x_worse / bc[1],
                         best_product_both=None if b2 is None else str(b2.reagent_name) + " -> " + b2["product"],
                         best_product_both_x=None if b2 is None else b2.x_worse,
                         best_conventional_both=None if bc2 is None else bc2[0], best_conventional_both_x=None if bc2 is None else bc2[1],
                         ratio_both=None if (b2 is None or bc2 is None) else b2.x_worse / bc2[1]))
    S = pd.DataFrame(rows).sort_values(["group", "good_enough"], ascending=[False, False])
    S.to_csv(f"{OUT}/mixtures.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 45)
    for grp in ("main", "borderline"):
        g = D[D.group == grp]
        s_ = S[S.group == grp]
        print(f"\n== {grp}: systems with a route {len(s_)} | with a good-enough product {int((s_.good_enough > 0).sum())}"
              f" | both models {int((s_.good_enough_both_models > 0).sum())} | bulk reagent {int((s_.good_enough_bulk > 0).sum())}"
              f" | conventional good enough {int(s_.best_conventional.notna().sum())}"
              f" | product good, no conventional {int(((s_.good_enough > 0) & s_.best_conventional.isna()).sum())}")
        print("pair-products:", len(g), "| reach 1.5 at x<=0.7:", int(g.reaches.sum()), "| also dissolved:", int(g.good_enough.sum()),
              "| crystallize:", int((g.soluble == "no").sum()), "| Tm unknown:", int((g.soluble == "Tm unknown").sum()))
    print(S[["pair", "group", "good_enough", "good_enough_both_models", "good_enough_bulk", "tm_unknown", "best_product", "best_product_x",
             "best_product_one_model", "best_conventional", "best_conventional_x", "ratio"]].to_string(index=False))
    u_ = D[D.soluble == "Tm unknown"]
    print("\nreachers with unknown melting point:")
    print(u_.groupby(["product", "reagent_name"]).size().rename("pair_products").reset_index().to_string(index=False))


if __name__ == "__main__":
    if CMD == "prescreen":
        prescreen()
    elif CMD == "amount":
        xreq(sys.argv[2])
    elif CMD == "conventional":
        conv(sys.argv[2])
    elif CMD == "best_conventional":
        conv_best(both=int(sys.argv[2:] == ["both"]))
    elif CMD == "final":
        final()
    else:
        sys.exit("steps: prescreen, amount <do2016|mu2>, conventional <do2016|mu2>, best_conventional [both], final")
