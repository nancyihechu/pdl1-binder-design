"""Extract AF2 model_1 metrics for every design that has AF2 output.

model_1 everywhere, deliberately: dl_binder_design/af2_initial_guess/predict.py uses
self.model_name = "model_1_ptm" and a single forward pass, so the literature thresholds
were calibrated on ONE model, not a best-of-5 ranking. For the 8C run (--num-models 1)
model_1 IS rank_001; for the 8B run (--num-models 5) model_1 can be any rank, so files
are matched on "_model_1_seed_", never on rank.

Metric definitions, sourced:
  af2_binder_plddt       mean pLDDT over binder residues
  af2_pae_interaction    mean pAE over interchain residue pairs, BOTH blocks
                         (Bennett et al. 2023 Nat Commun 14:2625: pae_interaction_total
                          = (pae_interaction1 + pae_interaction2)/2)
  af2_binder_rmsd_self   binder Ca RMSD, binder superimposed on itself = "monomer vs design"
                         (Watson et al. 2023 Nature 620:1089, EDF 8F)
Target chain identified by SEQUENCE, never by length (the Phase 6D bug).
"""
import os, sys, json, glob, csv
from multiprocessing import Pool
import numpy as np, gemmi

sys.path.insert(0, os.path.abspath("work/8c"))
from af2_metrics import one, TARGET          # reuse the verified metric code verbatim

def collect_model1(run_dirs, want, paths):
    """Index every model_1 pdb/json pair once, then look designs up."""
    idx = {}
    for rd in run_dirs:
        for p in glob.glob(f"{rd}/*_unrelaxed_rank_*_model_1_seed_*.pdb"):
            base = os.path.basename(p)
            did = base.split("_unrelaxed_rank_")[0]
            s = p.replace("_unrelaxed_rank_", "_scores_rank_").replace(".pdb", ".json")
            if os.path.exists(s):
                idx[did] = (p, s)
    jobs, miss = [], []
    for did in sorted(want):
        if did in idx: jobs.append((did, idx[did][0], idx[did][1], paths[did]))
        else:          miss.append(did)
    return jobs, miss

if __name__ == "__main__":
    out_csv = sys.argv[1]
    run_dirs = sys.argv[2:]
    want, paths, meta = set(), {}, {}
    with open("runs/campaign/analysis/designs_long.csv") as fh:
        for row in csv.DictReader(fh):
            d = row["design_id"]; want.add(d)
            paths[d] = row["designed_structure_path"]
            meta[d] = (row["cell"], row["binder_length"])
    print(f"designs in campaign table: {len(want)}")
    jobs, miss = collect_model1(run_dirs, want, paths)
    print(f"model_1 AF2 output found: {len(jobs)}   still missing: {len(miss)}")
    with Pool(8) as p: res = p.map(one, jobs, chunksize=16)
    bad = [r for r in res if r.get("err")]; ok = [r for r in res if not r.get("err")]
    print(f"parsed {len(ok)}  failed {len(bad)}")
    for r in bad[:5]: print("  FAIL", r["design_id"], r["err"])
    for r in ok:
        r["cell"], r["binder_length"] = meta[r["design_id"]]
    with open(out_csv, "w", newline="") as fh:
        cols = ["design_id","cell","binder_length","af2_binder_plddt","af2_target_plddt",
                "af2_pae_interaction","af2_iptm","af2_ptm","af2_binder_rmsd_self",
                "af2_complex_rmsd","af2_binder_rmsd_target_aligned"]
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in sorted(ok, key=lambda x: x["design_id"]): w.writerow(r)
    json.dump(sorted(miss), open("work/export/af2_missing.json","w"))
    print("wrote", out_csv, len(ok), "rows;", len(miss), "missing ids ->  work/export/af2_missing.json")
