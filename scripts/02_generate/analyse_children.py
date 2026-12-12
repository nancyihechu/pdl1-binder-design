#!/usr/bin/env python
"""JOB 7 -- targeted refinement of two named designs: score every child on BOTH
scorers, then measure occlusion, epitope blocking and the full physics panel.

Children come from three places and are labelled by `source`:
  j7_s8    runs/job7/pd07_s8     24 new children of pdl1_96_120_spread_8_job1  (f=0.7)
  j7_s124  runs/job7/pd07_s124   18 new children of pdl1_71_95_spread_124_job0 (f=0.7)
  job4     runs/job4/pd07         6 EXISTING children of spread_124_job0, already
           generated at f=0.7 as a set-(e) fold representative and already scored by
           both models -- reused rather than regenerated, per instruction.

AF3 legs: min_ipae_coi and ptm_coi from each run's per_example_metrics.csv; the
binder-only RMSD leg is NEVER emitted under C_CRDGRP group 1 (6A.2c) and is recomputed
from the CIF pair with work/7c/rmsd_worker.py, as in Job 2.
AF2 legs: work/8c/af2_metrics.py on model_1, thresholds from Watson et al. 2023.
"""
import sys, os, csv, json, glob, subprocess
sys.path.insert(0, "/path/to/PROJECT5/work/blocking")
sys.path.insert(0, "/path/to/PROJECT5/work/physics")
import numpy as np
ROOT = "/path/to/PROJECT5"
PARENTS = {"pdl1_96_120_spread_8_job1": "s8", "pdl1_71_95_spread_124_job0": "s124"}
AF3 = dict(min_ipae=1.5, ptm=80.0, rmsd=2.5)
AF2 = dict(plddt=80.0, pae=10.0, rmsd=1.0)

def af3_rows(run):
    """key on example_id; the PARENT is the `task` column, which is exactly the parent
    design_id (verified on Job 4, where children are named <parent>_job<k>)."""
    f = f"{run}/inference_metrics/per_example_metrics.csv"
    if not os.path.exists(f): return {}
    return {r["example_id"]: r for r in csv.DictReader(open(f))}

if __name__ == "__main__":
    runs = [("pd07_s8",   f"{ROOT}/runs/job7/pd07_s8"),
            ("pd07_s124", f"{ROOT}/runs/job7/pd07_s124"),
            ("pd03_s124", f"{ROOT}/runs/job7/pd03_s124"),
            ("job4",      f"{ROOT}/runs/job4/pd07")]
    rows = []
    for src, run in runs:
        rr = af3_rows(run)
        for cid, r in rr.items():
            # `task` is the staged input's filename stem.  Job 4 staged <parent>.cif so its
            # task IS the parent; Job 7 staged <parent>_generated.cif, so strip that suffix.
            p = r.get("task", "")
            if p.endswith("_generated"): p = p[:-len("_generated")]
            if p not in PARENTS: continue
            # AF2 jobnames are PREFIXED with the run tag for the job7 runs, because 18
            # child ids are shared between pd07_s124 and pd03_s124.  Job 4's are not.
            rows.append(dict(source=src, run=run, child_id=cid, parent=p,
                             af2_job=(cid if src == "job4" else f"{src}__{cid}"),
                             f=(0.3 if src == "pd03_s124" else 0.7),
                             af3_min_ipae=float(r["oracle_ppi.min_ipae_coi"]),
                             af3_ptm=float(r["oracle_ppi.ptm_coi"]),
                             af3_plddt=float(r["oracle_ppi.plddt_coi"]),
                             af3_ipae=float(r["oracle_ppi.ipae_coi"]),
                             gen_cif=f"{run}/inference_samples/{cid}/{cid}_generated.cif",
                             ref_cif=glob.glob(f"{run}/inference_samples/{cid}/*_af3_ppi_refolded.cif")[0]
                                     if glob.glob(f"{run}/inference_samples/{cid}/*_af3_ppi_refolded.cif") else ""))
    print(f"children found: {len(rows)}")
    for src in ("pd07_s8", "pd07_s124", "pd03_s124", "job4"):
        n = [r for r in rows if r["source"] == src]
        print(f"   {src:8} {len(n):3d}  parents {sorted({r['parent'] for r in n})}")
    json.dump(rows, open(f"{ROOT}/work/job7/children_index.json", "w"), indent=1)
    print("wrote work/job7/children_index.json")
