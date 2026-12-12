#!/usr/bin/env python
"""Phase 13: the survivor lists at the middle and the strictest settings, and exactly
where the three current candidates fall out.  Reads work/gate/set639.csv only."""
import csv, json
P5 = "/path/to/PROJECT5"
R = list(csv.DictReader(open(f"{P5}/work/gate/set639.csv")))
for r in R:
    for k in ("binder_length", "fold", "count_of_22", "n_epitope_blocked",
              "n_buried_unsat_polar", "n_buried_unsat_polar_binder", "net_charge_pH7",
              "abs_charge", "free_cysteines", "n_hbonds_interface",
              "longest_same_residue_run"):
        r[k] = int(r[k])
    for k in ("occl_frac", "bsa_total"):
        r[k] = float(r[k])
NAT = 1570.59
CAND = ["pdl1_71_95_spread_105_job2", "pdl1_50_70_spread_11_job2",
        "pdl1_71_95_nohot_201_job0"]

SETTINGS = {
    "middle":  dict(buns=6, chg=8, bsa=NAT,    cys=0),
    "strict":  dict(buns=2, chg=6, bsa=2000.0, cys=0),
    "strict_b": dict(buns=4, chg=4, bsa=2000.0, cys=0),
    "strict_c": dict(buns=2, chg=4, bsa=NAT,    cys=0),
    "tightest_of_all": dict(buns=2, chg=4, bsa=2000.0, cys=0),
}

def fails(r, s):
    f = []
    if r["n_buried_unsat_polar"] > s["buns"]:
        f.append(f"buried unsat polars {r['n_buried_unsat_polar']} > {s['buns']}")
    if r["abs_charge"] > s["chg"]:
        f.append(f"|net charge| {r['abs_charge']} > {s['chg']}")
    if r["bsa_total"] < s["bsa"]:
        f.append(f"buried area {r['bsa_total']:.0f} < {s['bsa']:.0f}")
    if r["free_cysteines"] > s["cys"]:
        f.append(f"free cysteines {r['free_cysteines']} > {s['cys']}")
    return f

out = {}
for name, s in SETTINGS.items():
    keep = sorted([r for r in R if not fails(r, s)], key=lambda r: -r["bsa_total"])
    folds = sorted({r["fold"] for r in keep})
    out[name] = dict(setting=s, designs=len(keep), folds=len(folds),
                     guidance={g: sum(1 for r in keep if r["guidance"] == g)
                               for g in ("nohot", "focused", "spread")},
                     design_ids=[r["design_id"] for r in keep])
    print(f"\n### {name}: buns<={s['buns']}, |q|<={s['chg']}, "
          f"bsa>={s['bsa']:.0f}, free Cys 0  ->  {len(keep)} designs, "
          f"{len(folds)} folds  {out[name]['guidance']}")
    if len(keep) <= 20:
        print(f"  {'design':34s} {'fold':>5s} {'L':>4s} {'buns':>5s} {'q':>4s} "
              f"{'bsa':>8s} {'HB':>4s} {'c22':>4s} {'occl':>6s} {'blk':>6s}")
        for r in keep:
            print(f"  {r['design_id']:34s} {r['fold']:5d} {r['binder_length']:4d} "
                  f"{r['n_buried_unsat_polar']:5d} {r['net_charge_pH7']:4d} "
                  f"{r['bsa_total']:8.1f} {r['n_hbonds_interface']:4d} "
                  f"{r['count_of_22']:4d} {r['occl_frac']:6.3f} "
                  f"{r['n_epitope_blocked']:>3d}/21")
    with open(f"{P5}/work/gate/survivors_{name}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(R[0]))
        w.writeheader(); w.writerows(keep)

print("\n\n=== DO THE THREE CURRENT CANDIDATES PASS? ===")
cand_rep = {}
for d in CAND:
    r = next(x for x in R if x["design_id"] == d)
    cand_rep[d] = {}
    print(f"\n{d}  (fold {r['fold']}, {r['guidance']}, {r['binder_length']} aa)")
    print(f"   buns {r['n_buried_unsat_polar']}   q {r['net_charge_pH7']:+d}   "
          f"bsa {r['bsa_total']:.1f}   free Cys {r['free_cysteines']}")
    for name in ("middle", "strict"):
        f = fails(r, SETTINGS[name])
        cand_rep[d][name] = f or "PASS"
        print(f"   {name:8s}: " + ("PASS" if not f else "FAIL -- " + "; ".join(f)))
    # the strictest level of each criterion it would clear, others unconstrained
    lv = {}
    for b in (10, 6, 4, 2):
        if r["n_buried_unsat_polar"] <= b: lv["buns"] = b
    for c in (12, 10, 8, 6, 4):
        if r["abs_charge"] <= c: lv["chg"] = c
    lv["bsa"] = ("2000" if r["bsa_total"] >= 2000 else
                 "1571" if r["bsa_total"] >= NAT else "below natural")
    lv["cys"] = "0" if r["free_cysteines"] == 0 else f"{r['free_cysteines']}"
    print(f"   tightest level it clears: buns <= {lv.get('buns','none of them')}, "
          f"|q| <= {lv.get('chg','none of them')}, bsa >= {lv['bsa']}, "
          f"free Cys {lv['cys']}")
    cand_rep[d]["tightest_levels"] = lv
    cand_rep[d]["values"] = dict(fold=r["fold"], buns=r["n_buried_unsat_polar"],
                                 q=r["net_charge_pH7"], bsa=round(r["bsa_total"], 1),
                                 free_cys=r["free_cysteines"],
                                 occl=round(r["occl_frac"], 3),
                                 epitope_blocked=r["n_epitope_blocked"])
    for name in SETTINGS:
        if r["design_id"] in out[name]["design_ids"]:
            print(f"   present in: {name}")

json.dump(dict(settings=SETTINGS, results={k: {kk: vv for kk, vv in v.items()
                                               if kk != "design_ids"}
                                           for k, v in out.items()},
               candidates=cand_rep),
          open(f"{P5}/work/gate/survivors.json", "w"), indent=1, default=str)
print(f"\nwrote {P5}/work/gate/survivors.json and survivors_*.csv")
