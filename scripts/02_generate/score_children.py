#!/usr/bin/env python
"""JOB 7 -- score every child on BOTH scorers and measure occlusion, epitope blocking
and the full physics panel.  Reuses the project's own workers unchanged:
  work/7c/rmsd_worker.py       the AF3 binder-only RMSD leg, recomputed from the CIF pair
                               (never emitted under C_CRDGRP group 1 -- 6A.2c)
  work/8c/af2_metrics.py       the three AF2 legs on model_1
  work/blocking/blocking_worker.py   superposition RMSD, clashes, occlusion, epitope blocked
  work/physics/physics_worker2.py    the 17-column interface physics panel
Measured on the child's own AF3 refolded complex, matching every set-A number.
"""
import sys, os, csv, json, glob
sys.path[:0] = [f"/path/to/PROJECT5/work/{d}"
                for d in ("7c", "8c", "blocking", "physics")]
import numpy as np
import rmsd_worker, af2_metrics, blocking_worker
import physics_worker2 as w2
ROOT = "/path/to/PROJECT5"
AF2DIRS = {"job4":      sorted(glob.glob(f"{ROOT}/runs/job4af2/shard*")),
           "pd07_s8":   sorted(glob.glob(f"{ROOT}/runs/job7af2/shard*")),
           "pd07_s124": sorted(glob.glob(f"{ROOT}/runs/job7af2/shard*")),
           "pd03_s124": sorted(glob.glob(f"{ROOT}/runs/job7af2/shard*"))}
TH3 = dict(min_ipae=1.5, ptm=80.0, rmsd=2.5)
TH2 = dict(plddt=80.0, pae=10.0, rmsd=1.0)

def af2_for(jobname, src, design_cif):
    cid = jobname
    for rd in AF2DIRS.get(src, []):
        p = glob.glob(f"{rd}/{cid}_unrelaxed_rank_*model_1_seed_*.pdb")
        s = glob.glob(f"{rd}/{cid}_scores_rank_*model_1_seed_*.json")
        if p and s:
            return af2_metrics.one((cid, p[0], s[0], design_cif))
    return None

def main():
    idx = json.load(open(f"{ROOT}/work/job7/children_index.json"))
    out = []
    for c in idx:
        cid, src = c["child_id"], c["source"]
        rec = dict(c)
        # --- AF3 binder-only RMSD leg ---
        rec.update({"af3_rmsd": None, "af3_rmsd_why": ""})
        if c["ref_cif"]:
            pr = rmsd_worker.pair(c["gen_cif"], c["ref_cif"])
            if pr.get("ok"):
                rec["af3_rmsd"] = float(pr["binder_only_bb_rmsd"])
            else:
                rec["af3_rmsd_why"] = pr.get("why", "")
        # --- AF2 legs ---
        # af2_metrics.one ALWAYS returns an "err" key, empty on success -- test its value,
        # not its presence.  The RMSD leg is af2_binder_rmsd_self, the column the Phase 8C
        # filter and af2_metrics_all.csv use (binder superimposed on itself = fold error).
        a2 = af2_for(c["af2_job"], src, c["gen_cif"])
        if a2 and not a2.get("err"):
            rec.update(af2_binder_plddt=float(a2["af2_binder_plddt"]),
                       af2_pae_interaction=float(a2["af2_pae_interaction"]),
                       af2_binder_rmsd=float(a2["af2_binder_rmsd_self"]),
                       af2_iptm=float(a2["af2_iptm"]),
                       af2_target_plddt=float(a2["af2_target_plddt"]))
        else:
            rec.update(af2_binder_plddt=None, af2_pae_interaction=None, af2_binder_rmsd=None,
                       af2_why=(a2 or {}).get("err", "no AF2 output yet"))
        # --- verdicts ---
        rec["af3_pass"] = int(rec["af3_min_ipae"] <= TH3["min_ipae"] and
                              rec["af3_ptm"] >= TH3["ptm"] and
                              rec["af3_rmsd"] is not None and rec["af3_rmsd"] <= TH3["rmsd"])
        rec["af2_pass"] = int(rec["af2_binder_plddt"] is not None and
                              rec["af2_binder_plddt"] > TH2["plddt"] and
                              rec["af2_pae_interaction"] < TH2["pae"] and
                              rec["af2_binder_rmsd"] < TH2["rmsd"])
        rec["both_pass"] = int(rec["af3_pass"] and rec["af2_pass"])
        # --- blocking + physics on the child's own refold ---
        if c["ref_cif"]:
            b = blocking_worker.one((cid, src, c["ref_cif"]))
            for k in ("sup_rmsd", "n_clash_2p5", "n_contact_4p0", "occl_frac", "occl_frac_raw",
                      "n_epitope_blocked", "epitope_denom"):
                rec[k] = b.get(k)
            rec["blocking_err"] = b.get("err", "")
            p = w2.one((cid, c["ref_cif"]))
            for k, v in p.items():
                if k not in ("design_id", "binder_seq", "target_chain", "binder_chain"):
                    rec[f"phy_{k}"] = v
            rec["binder_seq"] = p.get("binder_seq", "")
            rec["phy_err"] = p.get("err", "")
        out.append(rec)
    cols = sorted({k for r in out for k in r})
    with open(f"{ROOT}/work/job7/children_scored.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for r in out: w.writerow(r)
    json.dump(out, open(f"{ROOT}/work/job7/children_scored.json", "w"), indent=1, default=str)
    print(f"scored {len(out)} children -> work/job7/children_scored.csv ({len(cols)} cols)")
    for src in ("pd07_s8", "pd07_s124", "pd03_s124", "job4"):
        g = [r for r in out if r["source"] == src]
        if not g: continue
        print(f"  {src:8} n={len(g):3d}  AF3 pass {sum(r['af3_pass'] for r in g):3d}  "
              f"AF2 pass {sum(r['af2_pass'] for r in g):3d}  BOTH {sum(r['both_pass'] for r in g):3d}")

if __name__ == "__main__":
    main()
