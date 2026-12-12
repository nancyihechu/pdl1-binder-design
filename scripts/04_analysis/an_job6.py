#!/usr/bin/env python
"""JOB 6 analysis: 1,116 children (f=0.3) of the 186 BOTH-PASS fold representatives,
paired against their own parents, with Job 3's measured re-score noise as the band.

Parent native values: work/physics/master_bothpass.csv (the same six legs the headline
filter uses, AF3 binder-only RMSD leg included).
Margin convention: each leg's distance to its own threshold divided by that leg's IQR
across the 1,981 both-pass designs (work/job6/leg_iqr.json), signed so + = passing --
the Phase 9 spread normalisation, unchanged.
"""
import csv, json, collections, statistics as st
ROOT="/path/to/PROJECT5"
IQR=json.load(open(f"{ROOT}/work/job6/leg_iqr.json"))
TH3=dict(min_ipae=1.5, ptm=80.0, rmsd=2.5); TH2=dict(plddt=80.0, pae=10.0, rmsd=1.0)
# Job 3's measured within-shortlist re-score noise (both scorers, 100 both-pass designs)
J3=dict(af3_min_ipae=(0.025,0.0805,0.28), af3_ptm=(0.0,1.0,2.0), af3_rmsd=(0.2221,0.4976,0.7797),
        af2_plddt=(0.1752,1.5563,58.0745), af2_pae=(0.0855,0.702,18.4099),
        af2_rmsd=(0.013,0.186,8.71))                  # (median|d|, p90|d|, max|d|)
BAND_7B = 0.604   # 7B's 10%-flip margin on af3_min_ipae, WHOLE campaign (all verdicts)

def margins(d):
    return dict(af3_min_ipae=(TH3["min_ipae"]-d["af3_min_ipae"])/IQR["af3_min_ipae"],
                af3_ptm=(d["af3_ptm"]-TH3["ptm"])/IQR["af3_ptm"],
                af3_rmsd=(TH3["rmsd"]-d["af3_rmsd"])/IQR["af3_rmsd"],
                af2_plddt=(d["af2_plddt"]-TH2["plddt"])/IQR["af2_plddt"],
                af2_pae=(TH2["pae"]-d["af2_pae"])/IQR["af2_pae"],
                af2_rmsd=(TH2["rmsd"]-d["af2_rmsd"])/IQR["af2_rmsd"])

PAR={}
for r in csv.DictReader(open(f"{ROOT}/work/physics/master_bothpass.csv")):
    PAR[r["design_id"]]=dict(af3_min_ipae=float(r["af3_min_ipae_coi"]),
        af3_ptm=float(r["af3_ptm_coi"]), af3_rmsd=float(r["af3_binder_only_rmsd"]),
        af2_plddt=float(r["af2_binder_plddt"]), af2_pae=float(r["af2_pae_interaction"]),
        af2_rmsd=float(r["af2_binder_rmsd"]), cell=r["cell"], guidance=r["guidance"],
        fold=r["fold_id"], L=int(r["binder_length"]), c22=int(r["count_of_22"]))
REP={r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/job6/representatives.csv"))}
K=list(csv.DictReader(open(f"{ROOT}/work/j46/job6_children.csv")))
f=lambda v: None if v in ("","None",None) else float(v)
for k in K:
    for c in ("af3_min_ipae","af3_ptm","af3_rmsd","af2_binder_plddt",
              "af2_pae_interaction","af2_binder_rmsd"): k[c]=f(k[c])
pars=sorted({k["parent"] for k in K})
print(f"children {len(K)}   parents {len(pars)}   reps file {len(REP)}")
miss=[p for p in pars if p not in PAR]
print(f"parents not in the both-pass master table: {len(miss)} {miss[:3]}")
have2=sum(1 for k in K if k["af2_binder_plddt"] is not None)
print(f"children with AF2: {have2}/{len(K)}")

# ---- AF3 verdict retention, children vs the Job 3 re-score control -----------------
a3=sum(int(k["af3_pass"]) for k in K)
print(f"\n=== AF3 leg, children of designs that ALREADY PASS ===")
print(f"  children still AF3-pass           {a3}/{len(K)} = {100*a3/len(K):.1f}%")
pw=sum(1 for p in pars if any(int(k['af3_pass']) for k in K if k['parent']==p))
print(f"  parents with >=1 AF3-pass child   {pw}/{len(pars)} = {100*pw/len(pars):.1f}%")
pall=sum(1 for p in pars if all(int(k['af3_pass']) for k in K if k['parent']==p))
print(f"  parents with ALL 6 children AF3-pass {pall}/{len(pars)} = {100*pall/len(pars):.1f}%")
print(f"  JOB 3 CONTROL (plain AF3 re-score, 100 both-pass designs, new seed): 95/100 = 95.0%")

# ---- paired parent -> child deltas on every leg ------------------------------------
print(f"\n=== paired parent -> child, per leg (child minus parent; sign normalised so")
print(f"    POSITIVE = BETTER, i.e. toward passing).  Job 3 band = that leg's re-score")
print(f"    median|d| / p90|d| on the same kind of design. ===")
SIGN=dict(af3_min_ipae=-1, af3_ptm=+1, af3_rmsd=-1, af2_plddt=+1, af2_pae=-1, af2_rmsd=-1)
CH  =dict(af3_min_ipae="af3_min_ipae", af3_ptm="af3_ptm", af3_rmsd="af3_rmsd",
          af2_plddt="af2_binder_plddt", af2_pae="af2_pae_interaction", af2_rmsd="af2_binder_rmsd")
out={"n_children":len(K),"n_parents":len(pars),"af3_pass":a3,
     "parents_any_af3":pw,"parents_all_af3":pall,"legs":{}}
hdr=f"{'leg':14s} {'n':>5} {'par med':>8} {'kid med':>8} {'med delta':>10} {'mean delta':>10} {'% better':>9} {'|med d|>J3 p90?':>16}"
print(hdr)
for leg in SIGN:
    ds=[]; pv=[]; kv=[]
    for k in K:
        p=PAR.get(k["parent"]);  v=k[CH[leg]]
        if p is None or v is None: continue
        ds.append(SIGN[leg]*(v-p[leg])); pv.append(p[leg]); kv.append(v)
    if not ds: print(f"{leg:14s} {'--- no AF2 scores yet ---'}"); continue
    med=st.median(ds); mean=sum(ds)/len(ds); better=100*sum(1 for x in ds if x>0)/len(ds)
    j3m,j3p,j3x=J3[leg]
    print(f"{leg:14s} {len(ds):5d} {st.median(pv):8.3f} {st.median(kv):8.3f} "
          f"{med:+10.4f} {mean:+10.4f} {better:8.1f}% {'YES' if abs(med)>j3p else 'no':>16}")
    out["legs"][leg]=dict(n=len(ds), parent_median=round(st.median(pv),4),
        child_median=round(st.median(kv),4), median_delta=round(med,5),
        mean_delta=round(mean,5), pct_better=round(better,2),
        j3_median_abs=j3m, j3_p90_abs=j3p, j3_max_abs=j3x,
        exceeds_j3_p90=bool(abs(med)>j3p))

# ---- the worst-leg margin: the quantity Job 3 said predicts surviving a re-score ----
print(f"\n=== worst-leg margin in IQRs (min over the six legs; higher = more robust) ===")
if have2==len(K):
    pm=[]; km=[]; dd=[]
    for k in K:
        p=PAR.get(k["parent"])
        if p is None: continue
        mp=min(margins(p).values())
        mk=min(margins(dict(af3_min_ipae=k["af3_min_ipae"],af3_ptm=k["af3_ptm"],
            af3_rmsd=k["af3_rmsd"],af2_plddt=k["af2_binder_plddt"],
            af2_pae=k["af2_pae_interaction"],af2_rmsd=k["af2_binder_rmsd"])).values())
        pm.append(mp); km.append(mk); dd.append(mk-mp)
    print(f"  parent margin median {st.median(pm):.3f}   child margin median {st.median(km):.3f}")
    print(f"  median delta {st.median(dd):+.3f} IQRs   mean {sum(dd)/len(dd):+.3f}   "
          f"children more robust than their parent: {100*sum(1 for x in dd if x>0)/len(dd):.1f}%")
    best=collections.defaultdict(list)
    for k in K: best[k["parent"]].append(None)
    out["margin"]=dict(parent_median=round(st.median(pm),4), child_median=round(st.median(km),4),
                       median_delta=round(st.median(dd),4), mean_delta=round(sum(dd)/len(dd),4),
                       pct_more_robust=round(100*sum(1 for x in dd if x>0)/len(dd),2))
else:
    print("  (needs AF2 on Job 6's children -- not yet available)")
    out["margin"]=None
out["note_band"]=dict(j3_within_shortlist="median|d| 0.025, p90 0.0805, max 0.280 on af3_min_ipae",
    band_7B_10pct_flip=BAND_7B,
    caveat="7B's 0.604 band was fitted on the WHOLE campaign (pass+near-miss+fail); Job 3 "
           "showed that tail comes from bad designs. On both-pass designs the measured "
           "re-score spread on af3_min_ipae is 24x tighter (p90 0.0805).")
json.dump(out, open(f"{ROOT}/work/j46/job6_summary.json","w"), indent=1)
print("\nwrote work/j46/job6_summary.json")
