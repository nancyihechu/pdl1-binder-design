#!/usr/bin/env python
"""Phase 10 additions 3 + 4: per-set reporting and the beats-A question.
Sets stay SEPARATE and LABELLED throughout; nothing is ranked across sets without its label.
"""
import csv, json, os, sys
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr
ROOT = "/path/to/PROJECT5"
BAR = {"nohot": 19, "focused": 20, "spread": 21}
HOTS = {"nohot": 0, "focused": 3, "spread": 7}
PH = ["bsa_total", "bsa_binder", "n_hbonds_interface", "n_saltbridges_interface",
      "binder_buried_hydrophobic_frac", "n_buried_unsat_polar",
      "n_buried_unsat_polar_binder", "net_charge_pH7", "exposed_hydrophobic_frac",
      "exposed_hydrophobic_frac_sc", "free_cysteines", "longest_same_residue_run"]

sets = list(csv.DictReader(open(f"{ROOT}/work/physics/sets.csv")))
phA = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/physics_all1981.csv"))}
phR = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/physics_BCDE.csv"))}
epi = {r["key"]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/epitope_sets.csv"))}
ref = json.load(open(f"{ROOT}/work/physics/ref4zqk.json"))
clu = json.load(open(f"{ROOT}/work/physics/_cluster_out.json"))
survA = set(json.load(open(f"{ROOT}/work/physics/partA_survivors.json")))

cms = {}
for f in sorted(os.listdir(f"{ROOT}/work/physics/cms_shards")):
    for r in csv.DictReader(open(f"{ROOT}/work/physics/cms_shards/{f}")):
        if not r.get("err"):
            cms[r["key"]] = r
print(f"CMS rows loaded: {len(cms)}")

def chainname(r):
    return r["design_id"] if r["set"] == "E" else f'{r["cell"]}__{r["design_id"]}'

rows = []
for r in sets:
    key = f'{r["set"]}|{r["design_id"]}'
    p = phA.get(r["design_id"]) if r["set"] == "A" else phR.get(key)
    if p is None:
        p = phR.get(key)
    assert p is not None, key
    e = epi[key]
    d = dict(set=r["set"], design_id=r["design_id"], measure_source=r["measure_source"],
             cell=r["cell"], guidance=r["guidance"], binder_length=int(r["binder_length"]),
             parent=r["parent"], count_of_22=int(e["count_of_22"]),
             nonhotspot_count=int(e["nonhotspot_count"]),
             group_bar=BAR[r["guidance"]])
    d["passed_group_bar"] = int(d["count_of_22"] >= d["group_bar"])
    for c in PH:
        d[c] = float(p[c])
    d["binder_seq"] = p["binder_seq"]
    cm = cms.get(key)
    d["cms_binder_side"] = float(cm["cms_binder_side"]) if cm else ""
    d["cms_target_side"] = float(cm["cms_target_side"]) if cm else ""
    nm = chainname(r)
    d["fold_set"] = clu[f'set{r["set"]}']["map"].get(nm, "")
    d["fold_union"] = clu["UNION"]["map"].get(nm, "")
    d["in_A_survivors"] = int(r["set"] == "A" and r["design_id"] in survA)
    rows.append(d)
print(f"assembled {len(rows)} rows; CMS present for {sum(1 for r in rows if r['cms_binder_side'] != '')}")

# ---------- A's union-frame fold set, for private/shared ----------
A_union = {r["fold_union"] for r in rows if r["set"] == "A"}
print(f"\nset A occupies {len(A_union)} folds in the union frame "
      f"(its own clustering gives {clu['setA']['n_clusters']})")

print("\n" + "=" * 104)
print("PER-SET: epitope distribution (count of 22, hotspots included), on each set's own coordinates")
print("=" * 104)
print(f"{'set':4} {'n':>5} {'src':>13} {'folds':>6} {'min':>4} {'Q1':>5} {'med':>5} {'Q3':>5} {'max':>4} {'mean':>6}")
print(f"{'REF':4} {1:>5} {'crystal':>13} {'-':>6} {'-':>4} {'-':>5} {ref['count_of_22']:>5} {'-':>5} {'-':>4} {'-':>6}   <- 4ZQK natural (22 by construction)")
summ = {}
for sid in "ABCDE":
    s = [r for r in rows if r["set"] == sid]
    c = np.array([r["count_of_22"] for r in s]); q = np.percentile(c, [25, 50, 75])
    src = s[0]["measure_source"]
    print(f"{sid:4} {len(s):>5} {src:>13} {clu['set'+sid]['n_clusters']:>6} {c.min():>4} "
          f"{q[0]:>5.1f} {q[1]:>5.1f} {q[2]:>5.1f} {c.max():>4} {c.mean():>6.2f}")
    summ[sid] = {"n": len(s), "source": src, "folds_own": clu['set'+sid]['n_clusters'],
                 "epitope": {"min": int(c.min()), "q1": float(q[0]), "median": float(q[1]),
                             "q3": float(q[2]), "max": int(c.max()), "mean": float(c.mean())}}

print("\n" + "=" * 104)
print("PER-SET: designs clearing their GROUP'S bar (nohot>=19 / focused>=20 / spread>=21)")
print("=" * 104)
print(f"{'set':4} | " + " | ".join(f"{g+' (bar '+str(BAR[g])+')':>22}" for g in BAR) + " |    TOTAL")
print(f"{'':4} | " + " | ".join(f"{'pass/n  folds':>22}" for g in BAR) + " | designs folds")
for sid in "ABCDE":
    s = [r for r in rows if r["set"] == sid]
    cells, tot = [], []
    for g in BAR:
        sg = [r for r in s if r["guidance"] == g]
        k = [r for r in sg if r["passed_group_bar"]]
        tot += k
        cells.append(f"{len(k):>5}/{len(sg):<5} {len({r['fold_set'] for r in k}):>5}  ")
    print(f"{sid:4} | " + " | ".join(cells) + f" | {len(tot):>7} {len({r['fold_set'] for r in tot}):>5}")
    summ[sid]["bar"] = {g: {"pass": sum(1 for r in s if r["guidance"] == g and r["passed_group_bar"]),
                            "n": sum(1 for r in s if r["guidance"] == g)} for g in BAR}
    summ[sid]["bar_total"] = len(tot)
    summ[sid]["bar_total_folds"] = len({r['fold_set'] for r in tot})

print("\n" + "=" * 104)
print("PER-SET: physics medians, against set A and against the 4ZQK natural complex")
print("   p = Mann-Whitney two-sided vs set A (whole set vs whole set A); * <0.05 ** <0.01 *** <0.001")
print("=" * 104)
cols = PH + ["cms_binder_side", "cms_target_side"]
A_all = [r for r in rows if r["set"] == "A"]
A_sv = [r for r in rows if r["in_A_survivors"]]
hdr = f"{'column':32} {'4ZQK':>9} {'A all':>9} {'A surv':>9}" + "".join(f"{'  '+s:>13}" for s in "BCDE")
print(hdr); print("-" * len(hdr))
stats = {}
for c in cols:
    def med(lst):
        v = [r[c] for r in lst if r[c] != ""]
        return np.median(v) if v else float("nan")
    rv = ref.get(c, "")
    if c.startswith("cms"):
        rv = cms.get("REF|4zqk_crystal_PD1", {}).get(c, "")
        rv = float(rv) if rv not in ("", None) else float("nan")
    line = f"{c:32} {float(rv):>9.3f} {med(A_all):>9.3f} {med(A_sv):>9.3f}"
    stats[c] = {"ref": float(rv), "A_all": float(med(A_all)), "A_surv": float(med(A_sv))}
    for sid in "BCDE":
        s = [r for r in rows if r["set"] == sid]
        a = np.array([r[c] for r in A_all if r[c] != ""], dtype=float)
        b = np.array([r[c] for r in s if r[c] != ""], dtype=float)
        p = mannwhitneyu(a, b, alternative="two-sided").pvalue if len(b) and not (
            np.all(a == a[0]) and np.all(b == b[0]) and a[0] == b[0]) else 1.0
        st = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else " "
        line += f" {med(s):>9.3f}{st:<3}"
        stats[c][sid] = {"median": float(med(s)), "p_vs_A": float(p)}
    print(line)

print("\n=== CMS vs buried area (Spearman), within each set ===")
for sid in "ABCDE":
    s = [r for r in rows if r["set"] == sid and r["cms_binder_side"] != ""]
    if len(s) < 20: continue
    x = np.array([r["bsa_total"] for r in s]); y = np.array([r["cms_binder_side"] for r in s])
    yb = np.array([r["bsa_binder"] for r in s])
    print(f"  set {sid} (n={len(s)}): cms_binder_side vs bsa_total rho={spearmanr(x,y).statistic:+.3f}"
          f"   vs bsa_binder rho={spearmanr(yb,y).statistic:+.3f}")
    stats.setdefault("cms_corr", {})[sid] = {
        "n": len(s), "rho_bsa_total": float(spearmanr(x, y).statistic),
        "rho_bsa_binder": float(spearmanr(yb, y).statistic)}

print("\n" + "=" * 104)
print("PER-SET FOLDS: private to the set vs already in A, in ONE common (union) frame")
print("=" * 104)
print(f"{'set':4} {'folds (own run)':>16} {'folds in union frame':>21} {'shared with A':>14} {'PRIVATE':>9} {'% private':>10}")
for sid in "ABCDE":
    u = {r["fold_union"] for r in rows if r["set"] == sid}
    sh = len(u & A_union); pr = len(u - A_union)
    print(f"{sid:4} {clu['set'+sid]['n_clusters']:>16} {len(u):>21} {sh:>14} {pr:>9} "
          f"{100*pr/len(u):>9.1f}%")
    summ[sid]["union"] = {"folds": len(u), "shared_with_A": sh, "private": pr}
print(f"\nunion frame: {clu['UNION']['n']} distinct designs -> {clu['UNION']['n_clusters']} folds")

# ---------- THE QUESTION ----------
print("\n" + "=" * 104)
print("THE QUESTION: does any set hold designs that BEAT set A's survivors on physics")
print("              while ALSO covering the epitope well?")
print("=" * 104)
mA = {c: float(np.median([r[c] for r in A_sv])) for c in
      ["bsa_total", "n_hbonds_interface", "n_buried_unsat_polar"]}
print(f"Rule, stated in advance.  A design 'beats A's survivors on physics' if ALL of:")
print(f"   bsa_total            >= {mA['bsa_total']:.1f}   (A-survivor median)")
print(f"   n_hbonds_interface   >= {mA['n_hbonds_interface']:.0f}      (A-survivor median)")
print(f"   n_buried_unsat_polar <= 4       (strictly better than the A-survivor median of "
      f"{mA['n_buried_unsat_polar']:.0f}; the 4ZQK natural complex is {ref['n_buried_unsat_polar']})")
print("and 'covers the epitope well' if it clears its OWN group's bar (19/20/21).")
print("The first two reward a big, well-H-bonded interface; the third is the one standard")
print("pass/fail physics filter the epitope bar was shown to select AGAINST.\n")

def beats(r):
    return (r["bsa_total"] >= mA["bsa_total"] and
            r["n_hbonds_interface"] >= mA["n_hbonds_interface"] and
            r["n_buried_unsat_polar"] <= 4)
win = {}
for sid in "ABCDE":
    s = [r for r in rows if r["set"] == sid]
    b = [r for r in s if beats(r)]
    be = [r for r in b if r["passed_group_bar"]]
    win[sid] = be
    print(f"  set {sid}: {len(b):4d}/{len(s):4d} beat the physics rule; "
          f"{len(be):3d} of those also clear their bar  "
          f"({len({r['fold_union'] for r in be})} folds, "
          f"{len({r['fold_union'] for r in be} - A_union)} of them private to the set)")
json.dump({"summary": summ, "stats": stats,
           "A_union_folds": len(A_union),
           "winners": {sid: [r["design_id"] for r in win[sid]] for sid in win}},
          open(f"{ROOT}/work/physics/sets_analysis.json", "w"), indent=1, default=str)

# ---------- the CSV ----------
OUTC = f"{ROOT}/work/physics/sets_physics.csv"
colsout = ["set", "design_id", "measure_source", "cell", "guidance", "binder_length", "parent",
           "fold_set", "fold_union", "count_of_22", "nonhotspot_count", "group_bar",
           "passed_group_bar", "in_A_survivors"] + PH + \
          ["cms_binder_side", "cms_target_side", "binder_seq"]
refrow = {c: "" for c in colsout}
refrow.update(set="REF", design_id="4zqk_crystal_PD1", measure_source="crystal",
              cell="natural", guidance="natural", binder_length=ref["binder_length"],
              fold_set="", fold_union="", count_of_22=ref["count_of_22"],
              nonhotspot_count="", group_bar="", passed_group_bar="", in_A_survivors=0,
              binder_seq="")
for c in PH:
    refrow[c] = ref[c]
rr = cms.get("REF|4zqk_crystal_PD1")
refrow["cms_binder_side"] = rr["cms_binder_side"] if rr else ""
refrow["cms_target_side"] = rr["cms_target_side"] if rr else ""
out = [refrow] + sorted(rows, key=lambda r: (r["set"], -r["bsa_total"]))
with open(OUTC, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=colsout, extrasaction="ignore")
    w.writeheader(); w.writerows(out)
print(f"\nwrote {OUTC}  {len(out)} rows (1 REF + {len(rows)} designs), {len(colsout)} cols")
