#!/usr/bin/env python
"""JOB 3, AF2 half: AF2 scorer noise on the same 100 both-pass designs, 7B's table format,
plus the two-scorer shortlist-stability answer.
Repeat = --random-seed 1 (the campaign used ColabFold's default 0), same pickles, same
model_1 / 3 recycles. Metrics come from work/8c/af2_metrics.py's own `one()`, unmodified.
"""
import sys, os, csv, json, glob
sys.path.insert(0, os.path.abspath("work/8c"))
from af2_metrics import one
from multiprocessing import Pool
import numpy as np
from scipy.stats import spearmanr

ids=[r["design_id"] for r in csv.DictReader(open("work/job3/sample.csv"))]
OUT="runs/job3/af2_reseed"
jobs=[]
for d in ids:
    pdb=glob.glob(f"{OUT}/{d}_unrelaxed_rank_*_model_1_seed_*.pdb")
    if not pdb: print("no model_1 pdb:",d); continue
    p=pdb[0]; s=p.replace("_unrelaxed_rank_","_scores_rank_").replace(".pdb",".json")
    cif=f"work/job3/stage_af3/{d}.cif"
    assert os.path.exists(s) and os.path.exists(cif), d
    jobs.append((d,p,s,cif))
print(f"re-scored designs found: {len(jobs)}")
with Pool(8) as pool: recs=pool.map(one, jobs)
rep={r["design_id"]:r for r in recs if not r["err"]}
for r in recs:
    if r["err"]: print("FAILED",r["design_id"],r["err"])
print(f"parsed: {len(rep)}  failed: {len(recs)-len(rep)}")

orig={r["design_id"]:r for r in csv.DictReader(open("work/export/af2_metrics_all.csv"))}
M=[("af2_binder_plddt","af2_binder_plddt"),("af2_pae_interaction","af2_pae_interaction"),
   ("af2_binder_rmsd_self","af2_binder_rmsd_self")]
def q(x,p): return float(np.percentile(x,p))
print("\nAF2 NOISE, repeat minus original (7B table format)")
print(f"{'metric':<22}{'mean d':>9}{'med d':>9}{'SD d':>8}{'IQR d':>8}{'med|d|':>9}{'p90|d|':>9}{'max|d|':>9}{'ident':>8}{'rho':>7}")
summary={}
cols={}
for oc,rc in M:
    ds=[d for d in rep if d in orig]
    o=np.array([float(orig[d][oc]) for d in ds]); r=np.array([float(rep[d][rc]) for d in ds])
    cols[oc]=(ds,o,r); dd=r-o; ad=np.abs(dd); rho=spearmanr(o,r).statistic
    print(f"{oc:<22}{dd.mean():>9.3f}{np.median(dd):>9.3f}{dd.std(ddof=1):>8.3f}"
          f"{q(dd,75)-q(dd,25):>8.3f}{np.median(ad):>9.3f}{q(ad,90):>9.3f}{ad.max():>9.3f}"
          f"{int((ad<1e-9).sum()):>8}{rho:>7.3f}")
    summary[oc]={"mean_d":round(float(dd.mean()),4),"median_d":round(float(np.median(dd)),4),
      "sd_d":round(float(dd.std(ddof=1)),4),"median_abs_d":round(float(np.median(ad)),4),
      "p90_abs_d":round(float(q(ad,90)),4),"max_abs_d":round(float(ad.max()),4),
      "identical":int((ad<1e-9).sum()),"spearman":round(float(rho),4)}

# ---- two-scorer shortlist stability ----
af3o={r["design_id"]:r for r in csv.DictReader(open("runs/campaign/analysis/designs_long.csv"))}
bro ={r["design_id"]:float(r["binder_only_bb_rmsd"]) for r in csv.DictReader(open("work/7c/binder_rmsd.csv"))}
brr ={}
for line in open("work/job3/rmsd/all.jsonl"):
    x=json.loads(line)
    if x["ok"]: brr[x["_key"]]=x["binder_only_bb_rmsd"]
af3r={}
for f in glob.glob("runs/job3/af3_reseed/evaluation_metrics/per_example_metrics*.csv"):
    for r in csv.DictReader(open(f)): af3r["_".join(r["example_id"].split("_")[:-1])]=r
def p3(mi,pt,rm): return (mi<=1.5) and (pt>=80) and (rm<=2.5)
def p2(pl,pae,rm): return (pl>80) and (pae<10) and (rm<1.0)

ds=[d for d in rep if d in af3r and d in orig]
cnt={"both":0,"af3_only":0,"af2_only":0,"neither":0}
f3=f2=0
for d in ds:
    a3=p3(float(af3r[d]["oracle_ppi.min_ipae_coi"]),float(af3r[d]["oracle_ppi.ptm_coi"]),brr[d])
    a2=p2(float(rep[d]["af2_binder_plddt"]),float(rep[d]["af2_pae_interaction"]),float(rep[d]["af2_binder_rmsd_self"]))
    o3=p3(float(af3o[d]["af3_min_ipae_coi"]),float(af3o[d]["af3_ptm_coi"]),bro[d])
    o2=p2(float(orig[d]["af2_binder_plddt"]),float(orig[d]["af2_pae_interaction"]),float(orig[d]["af2_binder_rmsd_self"]))
    f3 += (o3!=a3); f2 += (o2!=a2)
    cnt["both" if (a3 and a2) else "af3_only" if a3 else "af2_only" if a2 else "neither"]+=1
n=len(ds)
print(f"\n=== SHORTLIST STABILITY on the repeat (n={n}, all were BOTH-PASS originally) ===")
print(f"  still both-pass        : {cnt['both']}/{n} = {100*cnt['both']/n:.0f} %")
print(f"  AF3-pass only now      : {cnt['af3_only']}")
print(f"  AF2-pass only now      : {cnt['af2_only']}")
print(f"  neither                : {cnt['neither']}")
print(f"\n=== WHICH SCORER IS NOISIER? (verdict flips out of {n}) ===")
print(f"  AF3 verdict flipped    : {f3}/{n} = {100*f3/n:.0f} %")
print(f"  AF2 verdict flipped    : {f2}/{n} = {100*f2/n:.0f} %")
print("\n  relative noise, median |d| as % of the metric's own median value")
for oc,rc in M:
    dsx,o,r=cols[oc]; print(f"    {oc:<22}{100*np.median(np.abs(r-o))/abs(np.median(o)):6.2f} %")

print(f"\n=== IS AF2 NOISE WORSE NEAR ITS THRESHOLDS? ===")
for oc,th in [("af2_binder_plddt",80.0),("af2_pae_interaction",10.0),("af2_binder_rmsd_self",1.0)]:
    dsx,o,r=cols[oc]; ad=np.abs(r-o); dist=np.abs(o-th); rho=spearmanr(dist,ad)
    k=len(o)//3; idx=np.argsort(dist)
    nr,md,fr=[np.median(ad[idx[s]]) for s in (slice(0,k),slice(k,2*k),slice(2*k,None))]
    print(f"  {oc:<22} near {nr:7.3f}  mid {md:7.3f}  far {fr:7.3f}   "
          f"Spearman {rho.statistic:+.3f}  p={rho.pvalue:.3f}")
summary["stability"]={"n":n,**cnt,"af3_flips":f3,"af2_flips":f2}
json.dump(summary, open("work/job3/noise_af2.json","w"), indent=1)
