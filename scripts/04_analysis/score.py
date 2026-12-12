#!/usr/bin/env python
"""Score every Job 4 and Job 6 child on BOTH scorers, the headline way.

Reuses the project's own workers unchanged:
  work/7c/rmsd_worker.py   the AF3 binder-only RMSD leg, recomputed from the CIF pair
                           (never emitted under C_CRDGRP group 1 -- 6A.2c)
  work/8c/af2_metrics.py   the three AF2 legs on model_1
AF3 min_ipae_coi and ptm_coi come straight from each run's per_example_metrics.csv.
Measured on the child's own AF3 refolded complex, matching every set-A number.
    usage: score.py <job4|job6> <out.csv>
"""
import sys, os, csv, glob, re
sys.path[:0] = [f"/path/to/PROJECT5/work/{d}" for d in ("7c","8c")]
from multiprocessing import Pool
import rmsd_worker, af2_metrics

ROOT="/path/to/PROJECT5"
TH3=dict(min_ipae=1.5, ptm=80.0, rmsd=2.5)
TH2=dict(plddt=80.0, pae=10.0, rmsd=1.0)
CFG={"job4": dict(run=f"{ROOT}/runs/job4/pd07", af2=f"{ROOT}/runs/job4af2", f=0.7),
     "job6": dict(run=f"{ROOT}/runs/job6/pd03", af2=f"{ROOT}/runs/job6af2", f=0.3)}

def af2_paths(af2root, cid):
    for rd in sorted(glob.glob(f"{af2root}/shard*")):
        p=glob.glob(f"{rd}/{cid}_unrelaxed_rank_*model_1_seed_*.pdb")
        s=glob.glob(f"{rd}/{cid}_scores_rank_*model_1_seed_*.json")
        if p and s: return p[0], s[0]
    return None, None

def work(a):
    cid, parent, gen, ref, af2root, mi, pt, pl, ip, wcr = a
    rec=dict(child_id=cid, parent=parent, af3_min_ipae=mi, af3_ptm=pt,
             af3_plddt=pl, af3_ipae=ip, af3_wc_rmsd=wcr,
             af3_rmsd=None, af3_rmsd_why="",
             af2_binder_plddt=None, af2_pae_interaction=None, af2_binder_rmsd=None,
             af2_iptm=None, af2_target_plddt=None, af2_why="")
    pr=rmsd_worker.pair(gen, ref)
    if pr.get("ok"): rec["af3_rmsd"]=float(pr["binder_only_bb_rmsd"])
    else:            rec["af3_rmsd_why"]=pr.get("why","")
    pdb, js = af2_paths(af2root, cid)
    if pdb:
        a2=af2_metrics.one((cid, pdb, js, gen))
        if not a2.get("err"):
            rec.update(af2_binder_plddt=float(a2["af2_binder_plddt"]),
                       af2_pae_interaction=float(a2["af2_pae_interaction"]),
                       af2_binder_rmsd=float(a2["af2_binder_rmsd_self"]),
                       af2_iptm=float(a2["af2_iptm"]),
                       af2_target_plddt=float(a2["af2_target_plddt"]))
        else: rec["af2_why"]=a2["err"]
    else: rec["af2_why"]="no AF2 output"
    rec["af3_pass"]=int(mi<=TH3["min_ipae"] and pt>=TH3["ptm"]
                        and rec["af3_rmsd"] is not None and rec["af3_rmsd"]<=TH3["rmsd"])
    rec["af2_pass"]=(int(rec["af2_binder_plddt"]>TH2["plddt"] and
                         rec["af2_pae_interaction"]<TH2["pae"] and
                         rec["af2_binder_rmsd"]<TH2["rmsd"])
                     if rec["af2_binder_plddt"] is not None else None)
    rec["both_pass"]=(int(rec["af3_pass"] and rec["af2_pass"])
                      if rec["af2_pass"] is not None else None)
    return rec

def main():
    which, out = sys.argv[1], sys.argv[2]
    C=CFG[which]
    rows=list(csv.DictReader(open(f"{C['run']}/inference_metrics/per_example_metrics.csv")))
    tasks=[]; missing=[]
    for r in rows:
        cid=r["example_id"]; parent=r["task"]
        d=f"{C['run']}/inference_samples/{cid}"
        gen, ref = f"{d}/{cid}_generated.cif", f"{d}/{cid}_af3_ppi_refolded.cif"
        if not (os.path.exists(gen) and os.path.exists(ref)): missing.append(cid); continue
        tasks.append((cid, parent, gen, ref, C["af2"],
                      float(r["oracle_ppi.min_ipae_coi"]), float(r["oracle_ppi.ptm_coi"]),
                      float(r["oracle_ppi.plddt_coi"]), float(r["oracle_ppi.ipae_coi"]),
                      float(r["refolded_backbone_rmsd.rmsd"])))
    print(f"{which}: {len(rows)} metric rows, {len(tasks)} with CIF pairs, {len(missing)} missing")
    with Pool(8) as p: res=p.map(work, tasks, chunksize=8)
    cols=["child_id","parent","f","af3_min_ipae","af3_ptm","af3_rmsd","af3_rmsd_why",
          "af3_plddt","af3_ipae","af3_wc_rmsd","af2_binder_plddt","af2_pae_interaction",
          "af2_binder_rmsd","af2_iptm","af2_target_plddt","af2_why",
          "af3_pass","af2_pass","both_pass"]
    for r in res: r["f"]=C["f"]
    with open(out,"w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); w.writeheader()
        for r in res: w.writerow(r)
    nr=sum(1 for r in res if r["af3_rmsd"] is None)
    na=sum(1 for r in res if r["af2_pass"] is None)
    print(f"  AF3 binder-only RMSD failures: {nr}   AF2 missing: {na}")
    print(f"  AF3 pass {sum(r['af3_pass'] for r in res)}/{len(res)}"
          f"   AF2 pass {sum(1 for r in res if r['af2_pass']==1)}"
          f"   BOTH {sum(1 for r in res if r['both_pass']==1)}")
    print(f"wrote {out}")

if __name__=="__main__": main()
