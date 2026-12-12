#!/usr/bin/env python
"""Assemble the master table for the 1,981 both-pass designs.

Columns pulled from files already on disk, nothing recomputed here:
  epitope count out of 22   <- work/export/epitope_counts.csv  (count_of_22)
  fold id                   <- work/export/_final_clusters.json['both_pass|POOLED']['map']
  AF3 legs                  <- runs/campaign/analysis/designs_long.csv (min_ipae_coi, ptm_coi)
                               work/7c/binder_rmsd.csv          (binder_only_bb_rmsd)
  AF2 legs                  <- work/export/af2_metrics_all.csv
  structure paths           <- designs_long.csv
"""
import csv, json, sys

ROOT = "/path/to/PROJECT5"

bp = set(json.load(open(f"{ROOT}/work/export/set_both_pass.json")))
clu = json.load(open(f"{ROOT}/work/export/_final_clusters.json"))["both_pass|POOLED"]
assert clu["n"] == 1981 and clu["n_clusters"] == 193, (clu["n"], clu["n_clusters"])
fold = {k.split("__", 1)[1]: v for k, v in clu["map"].items()}
assert len(fold) == 1981

epi = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/export/epitope_counts.csv"))}
af2 = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/export/af2_metrics_all.csv"))}
rms = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/7c/binder_rmsd.csv"))}
dl  = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/runs/campaign/analysis/designs_long.csv"))}
print(f"loaded  both_pass={len(bp)}  folds={clu['n_clusters']}  epitope={len(epi)} "
      f"af2={len(af2)} rmsd={len(rms)} designs_long={len(dl)}")

rows = []
for d in sorted(bp):
    r, a, m, g = dl[d], af2[d], rms[d], epi[d]
    assert a["cell"] == r["cell"] == g["cell"], d
    assert int(g["af3_pass"]) == 1 and int(g["af2_pass"]) == 1, d   # set sanity
    rows.append(dict(
        design_id=d, cell=r["cell"], guidance=r["guidance"], length_bin=r["length_bin"],
        binder_length=int(float(r["binder_length"])), fold_id=fold[d],
        count_of_22=int(g["count_of_22"]), nonhotspot_count=int(g["nonhotspot_count"]),
        af3_min_ipae_coi=float(r["af3_min_ipae_coi"]), af3_ptm_coi=float(r["af3_ptm_coi"]),
        af3_binder_only_rmsd=float(m["binder_only_bb_rmsd"]),
        af2_binder_plddt=float(a["af2_binder_plddt"]),
        af2_pae_interaction=float(a["af2_pae_interaction"]),
        af2_binder_rmsd=float(a["af2_binder_rmsd_self"]),
        refolded_path=r["refolded_structure_path"], designed_path=r["designed_structure_path"]))

# re-verify the both-pass definition from the raw legs, do not trust the set file alone
bad = [r["design_id"] for r in rows if not (
    r["af3_min_ipae_coi"] <= 1.5 and r["af3_ptm_coi"] >= 80 and r["af3_binder_only_rmsd"] <= 2.5
    and r["af2_binder_plddt"] > 80 and r["af2_pae_interaction"] < 10 and r["af2_binder_rmsd"] < 1.0)]
print(f"re-derived both-pass check: {len(rows)} rows, {len(bad)} violate the six legs")
assert not bad, bad[:5]

out = f"{ROOT}/work/physics/master_bothpass.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
print("wrote", out, len(rows), "rows")
