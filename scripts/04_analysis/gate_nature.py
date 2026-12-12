#!/usr/bin/env python
"""Phase 13b: the gate re-anchored to the natural complex's OWN measured values, run on
every blocking design in every set.

Thresholds are read out of work/physics/ref4zqk.json, not typed:
  buried unsatisfied polars <= its n_buried_unsat_polar
  |net charge|              <= |its net_charge_pH7|
  interface H-bonds         >= its n_hbonds_interface      (never gated before)
  buried area               >= its bsa_total
  free cysteines            =  its free_cysteines
Not one of them is a round number and not one is mine.

Universe: every design with blocks = 1 and alignment_ok = 1 in
work/blocking/blocking_sets.csv -- sets A, B, C, D and E, each reported separately.
Physics comes from work/physics/sets_physics.csv.  Folds are each set's own `fold_set`
ids, so a fold count here is comparable with that set's fold count elsewhere.

Set C is measured on AF2 model_1 coordinates and the rest on AF3 refolds (the Phase 10
coordinate rule), and C and D share 574 designs -- so the per-set rows are reported
separately and never summed into one total.
"""
import csv, json
from collections import Counter
P5 = "/path/to/PROJECT5"
rows = lambda p: list(csv.DictReader(open(p)))
ref = json.load(open(f"{P5}/work/physics/ref4zqk.json"))

TH = dict(buns=int(ref["n_buried_unsat_polar"]),
          chg=abs(int(ref["net_charge_pH7"])),
          hb=int(ref["n_hbonds_interface"]),
          bsa=float(ref["bsa_total"]),
          cys=int(ref["free_cysteines"]))
print("THRESHOLDS, every one read from ref4zqk.json:")
print(f"  buried unsatisfied polars <= {TH['buns']}")
print(f"  |net charge| at pH 7      <= {TH['chg']}")
print(f"  interface H-bonds         >= {TH['hb']}")
print(f"  buried area               >= {TH['bsa']} A^2")
print(f"  free cysteines            =  {TH['cys']}")

phy = {(r["set"], r["design_id"]): r for r in rows(f"{P5}/work/physics/sets_physics.csv")}
blk = rows(f"{P5}/work/blocking/blocking_sets.csv")

def num(r, k, f=float):
    return f(float(r[k]))

CRIT = ["buried unsat polars", "|net charge|", "interface H-bonds", "buried area",
        "free cysteines"]

def check(d):
    """returns the list of criteria this design FAILS"""
    f = []
    if d["buns"] > TH["buns"]: f.append("buried unsat polars")
    if d["absq"] > TH["chg"]:  f.append("|net charge|")
    if d["hb"]   < TH["hb"]:   f.append("interface H-bonds")
    if d["bsa"]  < TH["bsa"]:  f.append("buried area")
    if d["cys"]  > TH["cys"]:  f.append("free cysteines")
    return f

U = []
for r in blk:
    if r["blocks"] != "1" or r["alignment_ok"] != "1":
        continue
    p = phy[(r["set"], r["design_id"])]
    U.append(dict(set=r["set"], design_id=r["design_id"], guidance=p["guidance"],
                  cell=p["cell"], L=num(p, "binder_length", int),
                  fold=num(p, "fold_set", int), fold_union=num(p, "fold_union", int),
                  buns=num(p, "n_buried_unsat_polar", int),
                  q=num(p, "net_charge_pH7", int),
                  absq=abs(num(p, "net_charge_pH7", int)),
                  hb=num(p, "n_hbonds_interface", int),
                  bsa=num(p, "bsa_total"), cys=num(p, "free_cysteines", int),
                  occl=num(r, "occl_frac"), blocked=num(r, "n_epitope_blocked", int),
                  c22=num(p, "count_of_22", int), src=p["measure_source"]))
for d in U:
    d["fails"] = check(d)

SETS = ["A", "B", "C", "D", "E"]
NAME = {"A": "both pass", "B": "AF3 pass, AF2 fail", "C": "AF2 pass, AF3 fail",
        "D": "AF3 near-miss", "E": "passing 7A children"}

print("\n=== BLOCKING DESIGNS GATED, PER SET ===")
print(f"{'set':4s} {'what':22s} {'blocking':>9s} {'folds':>6s} {'ALL 5':>7s} "
      f"{'folds':>6s} {'4 of 5':>7s} {'folds':>6s}")
res = {}
for s in SETS:
    sub = [d for d in U if d["set"] == s]
    all5 = [d for d in sub if not d["fails"]]
    four = [d for d in sub if len(d["fails"]) == 1]
    res[s] = dict(blocking=len(sub), folds=len({d["fold"] for d in sub}),
                  all5=len(all5), all5_folds=len({d["fold"] for d in all5}),
                  four=len(four), four_folds=len({d["fold"] for d in four}),
                  four_missing=dict(Counter(d["fails"][0] for d in four)),
                  all5_ids=[d["design_id"] for d in all5],
                  four_ids=[(d["design_id"], d["fails"][0]) for d in four])
    r = res[s]
    print(f"{s:4s} {NAME[s]:22s} {r['blocking']:9d} {r['folds']:6d} "
          f"{r['all5']:7d} {r['all5_folds']:6d} {r['four']:7d} {r['four_folds']:6d}")
tot = sum(res[s]["all5"] for s in SETS)
print(f"\nALL FIVE CRITERIA, summed over the five sets: {tot} designs")
print("(sets C and D share 574 designs, so that sum double-counts; the per-set rows "
      "are the honest numbers)")

print("\n=== WHICH SINGLE CRITERION THE 4-of-5 DESIGNS MISS ===")
print(f"{'set':4s} " + " ".join(f"{c:>21s}" for c in CRIT))
for s in SETS:
    m = res[s]["four_missing"]
    print(f"{s:4s} " + " ".join(f"{m.get(c, 0):>21d}" for c in CRIT))

print("\n=== HOW MANY CRITERIA EACH BLOCKING DESIGN FAILS ===")
print(f"{'set':4s} " + " ".join(f"{'fails '+str(k):>9s}" for k in range(6)))
for s in SETS:
    sub = [d for d in U if d["set"] == s]
    c = Counter(len(d["fails"]) for d in sub)
    print(f"{s:4s} " + " ".join(f"{c.get(k, 0):>9d}" for k in range(6)))

print("\n=== PASS RATE OF EACH CRITERION ALONE, PER SET (designs) ===")
print(f"{'set':4s} {'n':>6s} " + " ".join(f"{c:>21s}" for c in CRIT))
for s in SETS:
    sub = [d for d in U if d["set"] == s]
    cells = [sum(1 for d in sub if c not in d["fails"]) for c in CRIT]
    print(f"{s:4s} {len(sub):6d} " + " ".join(f"{v:>21d}" for v in cells))

json.dump(dict(thresholds=TH, per_set=res), open(f"{P5}/work/gate/gate_nature.json", "w"),
          indent=1)
with open(f"{P5}/work/gate/blocking_all_gated.csv", "w", newline="") as f:
    cols = ["set", "design_id", "src", "guidance", "cell", "L", "fold", "fold_union",
            "buns", "q", "absq", "hb", "bsa", "cys", "occl", "blocked", "c22"]
    w = csv.writer(f)
    w.writerow(cols + ["n_fail", "fails"])
    for d in sorted(U, key=lambda d: (d["set"], len(d["fails"]), -d["bsa"])):
        w.writerow([d[c] for c in cols] + [len(d["fails"]), ";".join(d["fails"])])
print(f"\nwrote gate_nature.json and blocking_all_gated.csv ({len(U)} rows)")
