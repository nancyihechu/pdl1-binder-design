#!/usr/bin/env python
"""JOB 3, AF3 half: scorer noise on the 100 sampled both-pass designs, 7B's table format.
Original scores come from the campaign; the repeat is seed 90001. The binder-only RMSD leg is
recomputed from CIF pairs on BOTH sides, so the comparison is leg-for-leg.
"""
import csv, json, glob, math
import numpy as np
from scipy.stats import spearmanr

ids=[r["design_id"] for r in csv.DictReader(open("work/job3/sample.csv"))]
orig={r["design_id"]:r for r in csv.DictReader(open("runs/campaign/analysis/designs_long.csv"))}
obr ={r["design_id"]:float(r["binder_only_bb_rmsd"]) for r in csv.DictReader(open("work/7c/binder_rmsd.csv"))}
rbr ={}
for line in open("work/job3/rmsd/all.jsonl"):
    r=json.loads(line)
    if r["ok"]: rbr[r["_key"]]=r["binder_only_bb_rmsd"]

rep={}
for f in glob.glob("runs/job3/af3_reseed/evaluation_metrics/per_example_metrics*.csv"):
    for r in csv.DictReader(open(f)):
        rep["_".join(r["example_id"].split("_")[:-1])]=r

LEGS=[("af3_min_ipae_coi","oracle_ppi.min_ipae_coi",1.5,"max"),
      ("af3_ptm_coi","oracle_ppi.ptm_coi",80.0,"min"),
      ("af3_plddt_coi","oracle_ppi.plddt_coi",None,None),
      ("af3_ipae_coi","oracle_ppi.ipae_coi",None,None)]
pairs={}
for d in ids:
    if d not in rep: continue
    row={}
    for a,b,_,_ in LEGS: row[a]=(float(orig[d][a]), float(rep[d][b]))
    row["binder_only_rmsd"]=(obr[d], rbr[d])
    pairs[d]=row
print(f"designs with both scorings: {len(pairs)}\n")

def q(x,p): return float(np.percentile(x,p))
print("AF3 NOISE, repeat minus original (7B table format)")
print(f"{'metric':<22}{'mean d':>9}{'med d':>9}{'SD d':>8}{'IQR d':>8}{'med|d|':>9}{'p90|d|':>9}{'max|d|':>9}{'ident':>8}{'rho':>7}")
summary={}
for m in ["af3_min_ipae_coi","af3_ptm_coi","binder_only_rmsd","af3_plddt_coi","af3_ipae_coi"]:
    o=np.array([pairs[d][m][0] for d in pairs]); r=np.array([pairs[d][m][1] for d in pairs])
    dd=r-o; ad=np.abs(dd); rho=spearmanr(o,r).statistic
    print(f"{m:<22}{dd.mean():>9.3f}{np.median(dd):>9.3f}{dd.std(ddof=1):>8.3f}"
          f"{q(dd,75)-q(dd,25):>8.3f}{np.median(ad):>9.3f}{q(ad,90):>9.3f}{ad.max():>9.3f}"
          f"{int((ad<1e-9).sum()):>8}{rho:>7.3f}")
    summary[m]={"mean_d":round(float(dd.mean()),4),"median_d":round(float(np.median(dd)),4),
                "sd_d":round(float(dd.std(ddof=1)),4),"median_abs_d":round(float(np.median(ad)),4),
                "p90_abs_d":round(float(q(ad,90)),4),"max_abs_d":round(float(ad.max()),4),
                "identical":int((ad<1e-9).sum()),"spearman":round(float(rho),4)}

# AF3-leg verdict stability
def af3pass(mi,pt,rm): return (mi<=1.5) and (pt>=80) and (rm<=2.5)
chg=0; still=0
for d,v in pairs.items():
    a=af3pass(v["af3_min_ipae_coi"][0],v["af3_ptm_coi"][0],v["binder_only_rmsd"][0])
    b=af3pass(v["af3_min_ipae_coi"][1],v["af3_ptm_coi"][1],v["binder_only_rmsd"][1])
    still+= (b is True); chg += (a!=b)
print(f"\nAF3 LEG STABILITY on the sampled both-pass designs")
print(f"  all were AF3-pass originally        : {sum(1 for d,v in pairs.items() if af3pass(v['af3_min_ipae_coi'][0],v['af3_ptm_coi'][0],v['binder_only_rmsd'][0]))}/{len(pairs)}")
print(f"  still AF3-pass on the repeat        : {still}/{len(pairs)} = {100*still/len(pairs):.0f} %")
print(f"  AF3 verdict changed                 : {chg}/{len(pairs)}")

# is noise worse near the thresholds?
print(f"\nIS AF3 NOISE WORSE NEAR THE THRESHOLD?  (dist = |value - threshold| in native units)")
for m,th in [("af3_min_ipae_coi",1.5),("af3_ptm_coi",80.0),("binder_only_rmsd",2.5)]:
    o=np.array([pairs[d][m][0] for d in pairs]); ad=np.abs(np.array([pairs[d][m][1] for d in pairs])-o)
    dist=np.abs(o-th); rho=spearmanr(dist,ad)
    k=len(o)//3; idx=np.argsort(dist)
    near,mid,far=[np.median(ad[idx[s]]) for s in (slice(0,k),slice(k,2*k),slice(2*k,None))]
    print(f"  {m:<20} near {near:7.3f}  mid {mid:7.3f}  far {far:7.3f}   "
          f"Spearman(dist,|d|) {rho.statistic:+.3f}  p={rho.pvalue:.3f}")
json.dump(summary, open("work/job3/noise_af3.json","w"), indent=1)
