#!/usr/bin/env python
"""Phase 13b: the survivor list, and where the three current candidates sit."""
import csv, json
P5 = "/path/to/PROJECT5"
ref = json.load(open(f"{P5}/work/physics/ref4zqk.json"))
TH = dict(buns=2, chg=2, hb=14, bsa=float(ref["bsa_total"]), cys=0)
R = list(csv.DictReader(open(f"{P5}/work/gate/blocking_all_gated.csv")))
for r in R:
    for k in ("L", "fold", "fold_union", "buns", "q", "absq", "hb", "cys", "blocked",
              "c22", "n_fail"):
        r[k] = int(r[k])
    for k in ("bsa", "occl"):
        r[k] = float(r[k])

HDR = (f"{'set':4s} {'design':44s} {'guid':8s} {'L':>4s} {'fold':>5s} {'buns':>5s} "
       f"{'q':>4s} {'HB':>4s} {'bsa':>8s} {'Cys':>4s} {'occl':>6s} {'blk':>6s}")
def line(r):
    return (f"{r['set']:4s} {r['design_id']:44s} {r['guidance']:8s} {r['L']:4d} "
            f"{r['fold']:5d} {r['buns']:5d} {r['q']:4d} {r['hb']:4d} {r['bsa']:8.1f} "
            f"{r['cys']:4d} {r['occl']:6.3f} {r['blocked']:>3d}/21")

print("=== THE 6 DESIGNS THAT MATCH OR BEAT THE NATURAL COMPLEX ON ALL FIVE ===")
print(HDR)
surv = sorted([r for r in R if r["n_fail"] == 0], key=lambda r: (r["set"], -r["bsa"]))
for r in surv:
    print(line(r))
print(f"\n{'':4s} {'4ZQK natural complex':44s} {'natural':8s} "
      f"{ref['binder_length']:4d} {'--':>5s} {ref['n_buried_unsat_polar']:5d} "
      f"{ref['net_charge_pH7']:+4d} {ref['n_hbonds_interface']:4d} "
      f"{ref['bsa_total']:8.1f} {ref['free_cysteines']:4d} {'1.000':>6s} {'21/21':>6s}")
print("\nfold_union ids (one common clustering of all five sets), to show these are "
      "distinct shapes:")
print("  " + ", ".join(f"{r['design_id'].split('__')[-1][:28]}={r['fold_union']}"
                       for r in surv))
print(f"  distinct fold_union ids among the 6: "
      f"{len({r['fold_union'] for r in surv})}")

print("\n=== THE 4-of-5 DESIGNS THAT MISS ONLY ON INTERFACE H-BONDS OR BURIED AREA ===")
print("(the rarest misses; the H-bond criterion had never been gated before)")
print(HDR)
for r in sorted([x for x in R if x["n_fail"] == 1
                 and x["fails"] in ("interface H-bonds", "buried area",
                                    "free cysteines")],
                key=lambda r: (r["fails"], r["set"], -r["bsa"])):
    print(line(r) + f"   misses: {r['fails']}")

# ---------------- the three current candidates ----------------
print("\n\n=== THE THREE CURRENT CANDIDATES AGAINST NATURE'S OWN VALUES ===")
J7 = {r["child_id"] + "|" + r["source"]: r
      for r in csv.DictReader(open(f"{P5}/work/job7/children_scored.csv"))}
CAND = [("B1", "pdl1_50_70_spread_11_job2", None),
        ("B2", "pdl1_96_120_spread_8_job1_generated_rep10_job0", "pd07_s8"),
        ("B3", "pdl1_71_95_spread_124_job0", None)]
out = {}
for tag, did, src in CAND:
    if src is None:
        hits = [r for r in R if r["design_id"] == did]
        if not hits:
            print(f"\n{tag} {did}: NOT among the blocking designs of any set")
            continue
        r = hits[0]
        v = dict(where=f"set {r['set']} ({r['src']})", L=r["L"], fold=str(r["fold"]),
                 buns=r["buns"], q=r["q"], hb=r["hb"], bsa=r["bsa"], cys=r["cys"],
                 occl=r["occl"], blocked=r["blocked"], guidance=r["guidance"])
        if len(hits) > 1:
            v["where"] += " and " + ", ".join(f"set {h['set']}" for h in hits[1:])
    else:
        j = J7[did + "|" + src]
        v = dict(where=f"Job 7, run {src} (f={j['f']}) -- in NO set",
                 L=int(float(j["phy_binder_len_struct"])), fold="not clustered",
                 buns=int(float(j["phy_n_buried_unsat_polar"])),
                 q=int(float(j["phy_net_charge_pH7"])),
                 hb=int(float(j["phy_n_hbonds_interface"])),
                 bsa=float(j["phy_bsa_total"]),
                 cys=int(float(j["phy_free_cysteines"])),
                 occl=float(j["occl_frac"]),
                 blocked=int(float(j["n_epitope_blocked"])), guidance="spread")
    fails = []
    if v["buns"] > TH["buns"]: fails.append(f"buried unsat polars {v['buns']} > 2")
    if abs(v["q"]) > TH["chg"]: fails.append(f"|net charge| {abs(v['q'])} > 2")
    if v["hb"] < TH["hb"]: fails.append(f"interface H-bonds {v['hb']} < 14")
    if v["bsa"] < TH["bsa"]: fails.append(f"buried area {v['bsa']:.1f} < {TH['bsa']}")
    if v["cys"] > TH["cys"]: fails.append(f"free cysteines {v['cys']} > 0")
    v["fails"] = fails
    out[tag] = dict(design_id=did, **v)
    print(f"\n{tag}  {did}")
    print(f"    {v['where']},  {v['guidance']}, {v['L']} aa, fold {v['fold']}")
    print(f"    {'criterion':28s} {'nature':>10s} {'this design':>14s}   verdict")
    rowspec = [("buried unsat polars <= 2", 2, v["buns"], v["buns"] <= 2),
               ("|net charge| <= 2", "+2", f"{v['q']:+d}", abs(v["q"]) <= 2),
               ("interface H-bonds >= 14", 14, v["hb"], v["hb"] >= 14),
               (f"buried area >= {TH['bsa']}", f"{TH['bsa']:.1f}",
                f"{v['bsa']:.1f}", v["bsa"] >= TH["bsa"]),
               ("free cysteines = 0", 0, v["cys"], v["cys"] == 0)]
    for lab, nat, val, ok in rowspec:
        print(f"    {lab:28s} {str(nat):>10s} {str(val):>14s}   "
              f"{'pass' if ok else 'FAIL'}")
    print(f"    -> fails {len(fails)} of 5" +
          ("" if not fails else ": " + "; ".join(fails)))
json.dump(out, open(f"{P5}/work/gate/candidates_nature.json", "w"), indent=1)

# ---------------- the Job 7 pool, which is where B2 lives ----------------
print("\n\n=== THE JOB 7 POOL (B2's home), GATED THE SAME WAY ===")
print("Children of two single parents plus 6 Job-4 rows, the only designs in this\n      project that belong to NO set.")
jr = []
for k, j in J7.items():
    if j["phy_err"] or j["blocking_err"]:
        continue
    d = dict(child=j["child_id"], run=j["source"], f=j["f"],
             buns=int(float(j["phy_n_buried_unsat_polar"])),
             q=int(float(j["phy_net_charge_pH7"])),
             hb=int(float(j["phy_n_hbonds_interface"])),
             bsa=float(j["phy_bsa_total"]), cys=int(float(j["phy_free_cysteines"])),
             occl=float(j["occl_frac"]), both=j["both_pass"])
    jr.append(d)
blocking = [d for d in jr if d["occl"] >= 0.50]
all5 = [d for d in blocking if d["buns"] <= 2 and abs(d["q"]) <= 2 and d["hb"] >= 14
        and d["bsa"] >= TH["bsa"] and d["cys"] == 0]
print(f"  children with physics+blocking measured : {len(jr)}")
print(f"  of those, blocking (occl >= 0.50)       : {len(blocking)}")
print(f"  of those, clearing all five             : {len(all5)}")
print(f"  of those, both-pass as well             : "
      f"{sum(1 for d in blocking if d['both'] == '1')}")
