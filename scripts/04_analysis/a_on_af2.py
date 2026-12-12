#!/usr/bin/env python
"""COORDINATE-RULE CHECK: do set A's numbers shift when recomputed on AF2 coordinates
instead of AF3?  100 set-A designs, deterministic (evenly spaced in bsa_total rank, both
ends included), identical panel on both structures."""
import sys, csv, json, glob, os
import numpy as np
from scipy.stats import wilcoxon, spearmanr
sys.path.insert(0, "/path/to/PROJECT5/work/physics")
import physics_worker2 as w2
import epitope_sets as ep
ROOT = "/path/to/PROJECT5"

af2 = {}
for rd in sorted(glob.glob(f"{ROOT}/runs/8b/shard*") + glob.glob(f"{ROOT}/runs/8c/shard*")):
    for p in glob.glob(f"{rd}/*_unrelaxed_rank_*_model_1_seed_*.pdb"):
        af2[os.path.basename(p).split("_unrelaxed_rank_")[0]] = p
sets = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/sets.csv"))
        if r["set"] == "A"}
phys = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/physics_all1981.csv"))}
epi = {r["key"].split("|", 1)[1]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/epitope_sets.csv"))
       if r["key"].startswith("A|")}
order = sorted(sets, key=lambda d: (float(phys[d]["bsa_total"]), d))
pick = [order[i] for i in sorted({round(i * (len(order) - 1) / 99) for i in range(100)})]
print(f"sampled {len(pick)} set-A designs, bsa_total rank-evenly spaced incl. both ends",
      flush=True)

COLS = ["bsa_total", "bsa_binder", "n_hbonds_interface", "n_saltbridges_interface",
        "binder_buried_hydrophobic_frac", "n_buried_unsat_polar",
        "n_buried_unsat_polar_binder", "exposed_hydrophobic_frac", "count_of_22"]
rows = []
for n, d in enumerate(pick, 1):
    a2 = w2.one((d, af2[d])); assert not a2.get("err"), (d, a2)
    e2 = ep.one((d, af2[d], sets[d]["guidance"])); assert not e2.get("err"), (d, e2)
    r = {"design_id": d}
    for c in COLS:
        r[c + "_af3"] = float((epi[d] if c == "count_of_22" else phys[d])[c])
        r[c + "_af2"] = float(e2[c] if c == "count_of_22" else a2[c])
    rows.append(r)
    if n % 25 == 0:
        print(f"  {n}/{len(pick)}", flush=True)
with open(f"{ROOT}/work/physics/a_on_af2.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

print(f"\n{'column':34} {'AF3 med':>9} {'AF2 med':>9} {'med d':>8} {'med |d|':>8} "
      f"{'Spearman':>9} {'Wilcoxon p':>11}")
out = {}
for c in COLS:
    a = np.array([r[c + "_af3"] for r in rows]); b = np.array([r[c + "_af2"] for r in rows])
    dd = b - a
    try:
        p = wilcoxon(a, b).pvalue
    except Exception:
        p = float("nan")
    rho = spearmanr(a, b).statistic
    print(f"{c:34} {np.median(a):>9.3f} {np.median(b):>9.3f} {np.median(dd):>+8.3f} "
          f"{np.median(np.abs(dd)):>8.3f} {rho:>9.3f} {p:>11.2e}")
    out[c] = {"af3_med": float(np.median(a)), "af2_med": float(np.median(b)),
              "med_delta": float(np.median(dd)), "med_abs_delta": float(np.median(np.abs(dd))),
              "mean_delta": float(dd.mean()), "spearman": float(rho), "wilcoxon_p": float(p)}
json.dump({"n": len(rows), "cols": out}, open(f"{ROOT}/work/physics/a_on_af2.json", "w"), indent=1)
print("\nwrote a_on_af2.csv, a_on_af2.json")
