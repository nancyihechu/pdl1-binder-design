"""Re-pick one representative per both-pass fold, normalising each leg by its OBSERVED SPREAD.

Why the change: dividing each leg's margin by its own THRESHOLD (the first attempt) made
`ptm_coi` structurally the minimum for 173 of 186 folds, because ptm_coi is integer-valued and
tops out at 93, capping its fractional headroom at (93-80)/80 = 0.1625 while min_ipae_coi can
reach (1.5-0.785)/1.5 = 0.477. That is an artifact of the normaliser, not of design quality.

Spread = the INTERQUARTILE RANGE of that leg's native values across the both-pass population,
not the SD: 7B showed these metrics are heavy-tailed, and ptm_coi has only 14 distinct values,
so an SD is distorted by both. Margin is then measured in "IQRs of how much this metric actually
varies among passing designs", which is commensurable across legs by construction.

Representative = the design whose weakest leg, in IQR units, is strongest. Deterministic,
ties broken by design_id.
"""
import json, csv, collections, os, shutil
import numpy as np

ids=json.load(open("work/export/part1_both_pass.json"))
clu=json.load(open("work/export/_part1_clusters.json")); fold=clu["both_pass"]["map"]
d3={r["design_id"]:r for r in csv.DictReader(open("runs/campaign/analysis/designs_long.csv"))}
bo={r["design_id"]:float(r["binder_only_bb_rmsd"]) for r in csv.DictReader(open("work/7c/binder_rmsd.csv"))}
a2={r["design_id"]:r for r in csv.DictReader(open("work/export/af2_metrics_all.csv"))}

# (name, source column, threshold, sense) ; sense "max" = pass when value <= threshold
LEGS=[("af3_min_ipae","af3_min_ipae_coi",1.5,"max"),
      ("af3_ptm","af3_ptm_coi",80.0,"min"),
      ("af3_rmsd",None,2.5,"max"),
      ("af2_plddt","af2_binder_plddt",80.0,"min"),
      ("af2_pae","af2_pae_interaction",10.0,"max"),
      ("af2_rmsd","af2_binder_rmsd_self",1.0,"max")]
def native(d,leg):
    name,col,th,sense=leg
    if name=="af3_rmsd": return bo[d]
    return float(d3[d][col]) if col.startswith("af3") else float(a2[d][col])

V={leg[0]:np.array([native(d,leg) for d in ids]) for leg in LEGS}
IQR={}
print(f"{'leg':14s}{'IQR':>9s}{'SD':>9s}{'median margin (native)':>24s}{'in IQRs':>9s}")
for leg in LEGS:
    n,_,th,sense=leg; v=V[n]
    q=np.percentile(v,[25,75]); IQR[n]=float(q[1]-q[0])
    med=np.median(v); marg=(th-med) if sense=="max" else (med-th)
    print(f"{n:14s}{IQR[n]:>9.4f}{v.std(ddof=1):>9.4f}{marg:>24.4f}{marg/IQR[n]:>9.2f}")
json.dump(IQR, open("work/job6/leg_iqr.json","w"), indent=1)

def margins(d):
    out={}
    for leg in LEGS:
        n,_,th,sense=leg; v=native(d,leg)
        out[n]=((th-v) if sense=="max" else (v-th))/IQR[n]
    return out

rows=[]
for d in ids:
    m=margins(d)
    rows.append(dict(design_id=d, cell=d3[d]["cell"], fold=fold[f"{d3[d]['cell']}__{d}"],
                     worst_margin_iqr=min(m.values()), worst_leg=min(m,key=m.get),
                     **{k:round(v,4) for k,v in m.items()}))
assert all(r["worst_margin_iqr"]>=0 for r in rows), "a both-pass design has a NEGATIVE margin"
byfold=collections.defaultdict(list)
for r in rows: byfold[r["fold"]].append(r)
reps=sorted((max(rs,key=lambda x:(x["worst_margin_iqr"],x["design_id"])) for rs in byfold.values()),
            key=lambda x:x["design_id"])
print(f"\nfolds {len(byfold)}  representatives {len(reps)}")
print(" weakest leg of the reps:", dict(collections.Counter(r["worst_leg"] for r in reps)))
print(" weakest leg over all 1,970:", dict(collections.Counter(r["worst_leg"] for r in rows)))
w=[r["worst_margin_iqr"] for r in reps]; a=[r["worst_margin_iqr"] for r in rows]
print(f" worst-margin reps (IQRs): min {min(w):.3f} median {sorted(w)[len(w)//2]:.3f} max {max(w):.3f}")
print(f" worst-margin all  (IQRs): min {min(a):.3f} median {sorted(a)[len(a)//2]:.3f} max {max(a):.3f}")

old=set(json.load(open("work/job6/rep_ids.json")))
new={r["design_id"] for r in reps}
print(f"\n overlap with the threshold-normalised pick: {len(old&new)}/186 kept, {len(new-old)} changed")

cols=["design_id","cell","fold","worst_leg","worst_margin_iqr",
      "af3_min_ipae","af3_ptm","af3_rmsd","af2_plddt","af2_pae","af2_rmsd"]
with open("work/job6/representatives.csv","w",newline="") as fh:
    wr=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); wr.writeheader(); wr.writerows(reps)
json.dump(sorted(new), open("work/job6/rep_ids.json","w"))
D="work/job6/stage"; shutil.rmtree(D,ignore_errors=True); os.makedirs(D)
for r in reps: shutil.copy(d3[r["design_id"]]["designed_structure_path"], f"{D}/{r['design_id']}.cif")
print(" staged", len(os.listdir(D)), "CIFs (copied; originals untouched)")
