"""Re-pick set (e)'s representatives on the SAME spread normalisation used for the both-pass set.

Scale = the IQR of each leg's native values across the 1,970 BOTH-PASS designs (work/job6/leg_iqr.json),
reused deliberately rather than recomputed on set (e). Reason: set (e) contains the failures, so its
own IQRs are inflated by the bad tail and "1 IQR" would mean something different in each arm. Using
the passing population's IQR once makes a margin of -1.2 mean "1.2 passing-population IQRs below the
line" in both arms, so the two refinement arms are on one common scale.
Set (e)'s own IQRs are printed for transparency.
Representative = the design whose WORST leg (in IQRs) is least bad. Deterministic, ties by design_id.
"""
import json, csv, collections, os, shutil
import numpy as np
IQR=json.load(open("work/job6/leg_iqr.json"))
clu=json.load(open("work/export/_part1_clusters.json")); fold=clu["disagreement_pooled"]["map"]
ids=json.load(open("work/export/part1_disagreement_pooled.json"))
af3=set(json.load(open("work/8c/set_ppi2778.json")))
d3={r["design_id"]:r for r in csv.DictReader(open("runs/campaign/analysis/designs_long.csv"))}
bo={r["design_id"]:float(r["binder_only_bb_rmsd"]) for r in csv.DictReader(open("work/7c/binder_rmsd.csv"))}
a2={r["design_id"]:r for r in csv.DictReader(open("work/export/af2_metrics_all.csv"))}
LEGS=[("af3_min_ipae","af3_min_ipae_coi",1.5,"max"),("af3_ptm","af3_ptm_coi",80.0,"min"),
      ("af3_rmsd",None,2.5,"max"),("af2_plddt","af2_binder_plddt",80.0,"min"),
      ("af2_pae","af2_pae_interaction",10.0,"max"),("af2_rmsd","af2_binder_rmsd_self",1.0,"max")]
def native(d,leg):
    n,col,th,s=leg
    if n=="af3_rmsd": return bo[d]
    return float(d3[d][col]) if col.startswith("af3") else float(a2[d][col])
print(f"{'leg':14s}{'both-pass IQR (used)':>22s}{'set e own IQR':>16s}{'ratio':>8s}")
for leg in LEGS:
    v=np.array([native(d,leg) for d in ids]); q=np.percentile(v,[25,75]); own=q[1]-q[0]
    print(f"{leg[0]:14s}{IQR[leg[0]]:>22.4f}{own:>16.4f}{own/IQR[leg[0]]:>8.2f}")
def margins(d):
    return {leg[0]: (((leg[2]-native(d,leg)) if leg[3]=="max" else (native(d,leg)-leg[2]))/IQR[leg[0]])
            for leg in LEGS}
rows=[]
for d in ids:
    m=margins(d)
    rows.append(dict(design_id=d, cell=d3[d]["cell"], fold=fold[f"{d3[d]['cell']}__{d}"],
                     side=("af3_pass_af2_fail" if d in af3 else "af2_pass_af3_fail"),
                     worst_margin_iqr=min(m.values()), worst_leg=min(m,key=m.get),
                     **{k:round(v,4) for k,v in m.items()}))
byfold=collections.defaultdict(list)
for r in rows: byfold[r["fold"]].append(r)
reps=sorted((max(rs,key=lambda x:(x["worst_margin_iqr"],x["design_id"])) for rs in byfold.values()),
            key=lambda x:x["design_id"])
print(f"\nfolds {len(byfold)}  representatives {len(reps)}")
print(" weakest leg of reps:",dict(collections.Counter(r["worst_leg"] for r in reps)))
print(" by side:",dict(collections.Counter(r["side"] for r in reps)))
w=[r["worst_margin_iqr"] for r in reps]; a=[r["worst_margin_iqr"] for r in rows]
print(f" worst-margin reps (IQRs): min {min(w):.3f} median {sorted(w)[len(w)//2]:.3f} max {max(w):.3f}")
print(f" worst-margin all  (IQRs): min {min(a):.3f} median {sorted(a)[len(a)//2]:.3f} max {max(a):.3f}")
old=set(json.load(open("work/job4/rep_ids.json"))); new={r["design_id"] for r in reps}
print(f"\n overlap with the threshold-normalised pick: {len(old&new)}/288 kept, {len(new-old)} changed")
cols=["design_id","cell","fold","side","worst_leg","worst_margin_iqr",
      "af3_min_ipae","af3_ptm","af3_rmsd","af2_plddt","af2_pae","af2_rmsd"]
with open("work/job4/representatives.csv","w",newline="") as fh:
    wr=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); wr.writeheader(); wr.writerows(reps)
json.dump(sorted(new), open("work/job4/rep_ids.json","w"))
D="work/job4/stage"; shutil.rmtree(D,ignore_errors=True); os.makedirs(D)
for r in reps: shutil.copy(d3[r["design_id"]]["designed_structure_path"], f"{D}/{r['design_id']}.cif")
print(" staged",len(os.listdir(D)),"CIFs (copied; originals untouched)")
