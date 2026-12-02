"""Water phase of the 40 mixtures, and whether RED with a regenerated reagent can pay in them (Fig. 5a,
Extended Data Fig. 5). No thermodynamic model is used.

Water phase: a mixture is "decantable" when one of its organic components is immiscible with water by its compound
class (hydrocarbons, haloalkanes and acyclic ethers with six or more carbons, the holds_water columns of
organic_pairs.csv) or forms a measured heterogeneous azeotrope with water (ethyl acetate and n-butanol from the CRC
Handbook, 44th ed., as tabulated on Wikipedia, and dimethyl carbonate from measured data). It is "maybe decantable"
when one component is only partly miscible with water (the list below, azeotrope type not checked) and "homogeneous"
otherwise.
Entrainer: the best amide needs no more entrainer than the best conventional entrainer (ratio <= 1), among all
entrainers or among those both models can score.
Where the water can be decanted, removing it costs about the heat to boil the heteroazeotrope per mole of water it
carries (55-115 kJ/mol for the azeotropes below). This is less than the reaction heat alone of the regeneration of
2-cyanopyridine (104 kJ/mol at 310 C) and far less than its whole regeneration (430-436 kJ/mol).

Reads data/screening/organic_pairs.csv and data/screening/mixtures.csv. Writes output/screening/water_phase_groups.csv.
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA, OUT = f"{ROOT}/data/screening", f"{ROOT}/output/screening/water_phase_groups.csv"
os.makedirs(os.path.dirname(OUT), exist_ok=True)
# water-phase class of each organic: "immiscible" by compound class (hydrocarbons, haloalkanes and acyclic ethers
# with six or more carbons hold no water), "hetero" for measured heterogeneous azeotropes with water, "partial" for
# organics partly miscible with water whose azeotrope type was not checked
HETERO = {"ethyl acetate", "n-butanol", "dimethyl carbonate"}
PARTIAL = {"ethyl propionate", "n-propyl acetate", "isopropyl acetate", "n-butyl acetate", "methyl methacrylate",
           "methyl tert-butyl ether", "triethylamine", "butanone", "methyl acetate", "diethoxymethane", "phenol"}
# least heat to remove water as a heteroazeotrope, kJ per mol of water: azeotrope vapour per mol of water x its
# latent heat (organic layer refluxed); compositions (wt % water) from the CRC Handbook, 44th ed.
AZ = dict(benzene=(8.9, 78.11, 30.7), toluene=(20.2, 92.14, 33.2), **{"ethyl acetate": (8.1, 88.11, 31.9),
          "n-butanol": (44.5, 74.12, 43.8)})


def q_hetero(org):
    ww, mw, dh = AZ[org]
    xw = (ww / 18.015) / (ww / 18.015 + (100 - ww) / mw)
    return (xw * 40.65 + (1 - xw) * dh) / xw


holds = {}
for r in csv.DictReader(open(f"{DATA}/organic_pairs.csv")):
    holds[r["B"].strip()] = r["holds_water_B"] == "True"
    holds[r["C"].strip()] = r["holds_water_C"] == "True"


def wclass(org):
    if org in HETERO:
        return "hetero"
    if holds.get(org) is False:
        return "immiscible"
    if org in PARTIAL:
        return "partial"
    return "homogeneous"


def f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


rows = []
for r in csv.DictReader(open(f"{DATA}/mixtures.csv")):
    a, b = (x.strip() for x in r["pair"].split("/"))
    ca, cb = wclass(a), wclass(b)
    classes = {ca, cb}
    water = ("decantable" if classes & {"hetero", "immiscible"} else "maybe decantable" if "partial" in classes
             else "homogeneous")
    ratio, ratio_b = f(r["ratio"]), f(r["ratio_both"])
    good = int(r["good_enough"] or 0) > 0
    b_all = good and ratio is not None and ratio <= 1.0
    b_both = ratio_b is not None and 0 < ratio_b <= 1.0
    q_az = [round(q_hetero(o)) for o in (a, b) if o in AZ]
    verdict = ("both conditions can hold" if (b_all or b_both) and water == "homogeneous" else
               "amide needs more entrainer" if not (b_all or b_both) else "water decantable" if water == "decantable" else
               "water may be decantable")
    rows.append(dict(pair=r["pair"], group=r["group"], published_RED=r["published_RED"], good_products=r["good_enough"],
                     best_product=r["best_product"], ratio=ratio, ratio_both=ratio_b, amide_needs_less=b_all, amide_needs_less_both_models=b_both,
                     water_a=f"{a}: {ca}", water_b=f"{b}: {cb}", water=water,
                     q_hetero_kJ_per_mol=";".join(map(str, q_az)), verdict=verdict))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator='\n')
    w.writeheader()
    w.writerows(rows)
for g in ("main", "borderline"):
    sub = [x for x in rows if x["group"] == g]
    print(f"{g}: {len(sub)} systems")
    for k in ("amide needs more entrainer", "water decantable", "water may be decantable", "both conditions can hold"):
        names = [x["pair"] for x in sub if x["verdict"] == k]
        print(f"   {k}: {len(names)}" + ("" if k == "amide needs more entrainer" else ": " + ", ".join(
            f"{x['pair']} ({x['ratio'] if x['ratio'] else '-'}, both {x['ratio_both'] if x['ratio_both'] else '-'}, "
            f"{x['water']}, {x['q_hetero_kJ_per_mol'] or '-'})" for x in sub if x["verdict"] == k)))
    print("   water class of all: " + ", ".join(f"{k} {sum(1 for x in sub if x['water'] == k)}"
                                             for k in ("homogeneous", "maybe decantable", "decantable")))
    hom = sorted((x for x in sub if x["water"] == "homogeneous" and x["ratio"]), key=lambda x: x["ratio"])
    print("   homogeneous water, best ratios: " + ", ".join(f"{x['pair']} {x['ratio']:.2f}" for x in hom[:6]))
print("least heat to decant water as a heteroazeotrope (kJ/mol water):",
      ", ".join(f"{k} {q_hetero(k):.0f}" for k in AZ))
