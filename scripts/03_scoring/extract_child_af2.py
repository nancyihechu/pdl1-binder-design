"""AF2 model_1 metrics for the 1,382 passing partial-diffusion children.

Same metric code as the campaign (work/8c/af2_metrics.py:one), same literature filter
(Watson et al. 2023 EDF 8F), model_1 matched on "_model_1_seed_" and never on rank.
The "design" each child is compared against for the RMSD leg is the CHILD's own generated
CIF, not its parent -- the leg is "AF2 r.m.s.d. monomer vs design", i.e. self-consistency.
"""
import os, sys, csv, json, glob
from multiprocessing import Pool
sys.path.insert(0, os.path.abspath("work/8c"))
from af2_metrics import one

rows=[r for r in csv.DictReader(open("runs/pd/crossover_children.csv")) if r["verdict"]=="pass"]
idx={}
for rd in sorted(glob.glob("runs/job1/shard*")):
    for p in glob.glob(f"{rd}/*_unrelaxed_rank_*_model_1_seed_*.pdb"):
        did=os.path.basename(p).split("_unrelaxed_rank_")[0]
        s=p.replace("_unrelaxed_rank_","_scores_rank_").replace(".pdb",".json")
        if os.path.exists(s): idx[did]=(p,s)
jobs=[]; miss=[]
for r in rows:
    j=f"{r['run']}__{r['child_id']}"
    cif=f"runs/pd/{r['run']}/inference_samples/{r['child_id']}/{r['child_id']}_generated.cif"
    if j in idx and os.path.exists(cif): jobs.append((j, idx[j][0], idx[j][1], cif))
    else: miss.append(j)
print(f"passing children {len(rows)}  with AF2 model_1 output {len(jobs)}  missing {len(miss)}")
with Pool(8) as p: res=p.map(one, jobs, chunksize=16)
bad=[x for x in res if x.get("err")]; ok=[x for x in res if not x.get("err")]
print(f"parsed {len(ok)}  failed {len(bad)}")
for x in bad[:5]: print("  FAIL",x["design_id"],x["err"])
meta={f"{r['run']}__{r['child_id']}":r for r in rows}
PL,PAE,RMS=80.0,10.0,1.0
out=[]
for x in ok:
    m=meta[x["design_id"]]
    out.append(dict(child=x["design_id"], run=m["run"], parent=m["parent_id"],
        binder_length=x["binder_len"],
        af2_binder_plddt=round(x["af2_binder_plddt"],3),
        af2_pae_interaction=round(x["af2_pae_interaction"],3),
        af2_binder_rmsd_self=round(x["af2_binder_rmsd_self"],3),
        af2_iptm=round(x["af2_iptm"],3),
        af2_pass=int(x["af2_binder_plddt"]>PL and x["af2_pae_interaction"]<PAE
                     and x["af2_binder_rmsd_self"]<RMS),
        af3_min_ipae_coi=m["af3_min_ipae_coi"], af3_ptm_coi=m["af3_ptm_coi"],
        af3_whole_rmsd=m["rmsd"]))
out.sort(key=lambda x:x["child"])
with open("work/job1/children_af2.csv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print("wrote work/job1/children_af2.csv",len(out),"rows")
