#!/usr/bin/env python
"""PART B stats: survivors of the Part A per-group bar vs 200 RANDOM designs that failed it.
RNG: numpy default_rng(seed=20261205), seed recorded so the sample is reproducible."""
import csv, json
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
ROOT="/path/to/PROJECT5"
SEED=20261205; NCTL=200

m={r["design_id"]:r for r in csv.DictReader(open(f"{ROOT}/work/physics/master_bothpass.csv"))}
ph={r["design_id"]:r for r in csv.DictReader(open(f"{ROOT}/work/physics/physics_all1981.csv"))}
assert set(m)==set(ph), (len(m),len(ph))
surv=set(json.load(open(f"{ROOT}/work/physics/partA_survivors.json")))
fail=sorted(set(m)-surv)
print(f"survivors {len(surv)}   failed the bar {len(fail)}")
rng=np.random.default_rng(SEED)
ctl=sorted(rng.choice(np.array(fail),size=NCTL,replace=False).tolist())
assert len(set(ctl))==NCTL and not (set(ctl)&surv)
json.dump({"seed":SEED,"n":NCTL,"ids":ctl},open(f"{ROOT}/work/physics/partB_controls.json","w"),indent=1)
print(f"controls {len(ctl)} drawn with numpy default_rng({SEED})")
print("  control guidance mix:", {g:sum(1 for d in ctl if m[d]['guidance']==g) for g in ['nohot','focused','spread']})
print("  survivor guidance mix:", {g:sum(1 for d in surv if m[d]['guidance']==g) for g in ['nohot','focused','spread']})

NUM=["bsa_total","bsa_binder","n_hbonds_interface","n_saltbridges_interface",
     "binder_buried_hydrophobic_frac","n_buried_unsat_polar","n_buried_unsat_polar_binder",
     "net_charge_pH7","exposed_hydrophobic_frac","exposed_hydrophobic_frac_sc",
     "free_cysteines","longest_same_residue_run"]
def vec(ids,c): return np.array([float(ph[d][c]) for d in ids])

def table(a_ids,b_ids,la,lb):
    print(f"\n{'column':34} {la+' med':>10} {lb+' med':>10} {'diff':>8} "
          f"{'U p':>10} {la+' IQR':>16} {lb+' IQR':>16}")
    out={}
    for c in NUM:
        A,B=vec(a_ids,c),vec(b_ids,c)
        if np.all(A==A[0]) and np.all(B==B[0]) and A[0]==B[0]:
            p=1.0; U=float('nan')
        else:
            U,p=mannwhitneyu(A,B,alternative="two-sided")
        qa=np.percentile(A,[25,75]); qb=np.percentile(B,[25,75])
        star="***" if p<0.001 else "**" if p<0.01 else "*" if p<0.05 else ""
        print(f"{c:34} {np.median(A):>10.3f} {np.median(B):>10.3f} "
              f"{np.median(A)-np.median(B):>+8.3f} {p:>10.2e}{star:<3} "
              f"[{qa[0]:.2f},{qa[1]:.2f}]".ljust(0).rjust(16)+f" [{qb[0]:.2f},{qb[1]:.2f}]".rjust(16))
        out[c]={"median_a":float(np.median(A)),"median_b":float(np.median(B)),
                "mean_a":float(A.mean()),"mean_b":float(B.mean()),
                "iqr_a":[float(qa[0]),float(qa[1])],"iqr_b":[float(qb[0]),float(qb[1])],
                "U":float(U),"p":float(p),"n_a":int(A.size),"n_b":int(B.size)}
    return out

res={}
print("\n" + "="*110)
print("TEST 1 (as specified): all 93 survivors vs the 200 random controls")
print("="*110)
res["all"]=table(sorted(surv),ctl,"surv","ctl")

sp_s=[d for d in sorted(surv) if m[d]["guidance"]=="spread"]
sp_c=[d for d in ctl if m[d]["guidance"]=="spread"]
print("\n" + "="*110)
print(f"TEST 2 (confound control): spread only -- {len(sp_s)} survivors vs {len(sp_c)} controls")
print("  needed because 89/93 survivors are `spread`, so TEST 1 partly compares guidance settings")
print("="*110)
res["spread_only"]=table(sp_s,sp_c,"surv","ctl")

# free cysteines / long runs are near-constant: report counts not just medians
print("\n=== flag counts (not medians) ===")
for c,thr,lab in [("free_cysteines",1,">=1 free Cys"),("longest_same_residue_run",4,"run >=4"),
                  ("net_charge_pH7",0,"net charge |q| >= 8")]:
    f=lambda ids: sum(1 for d in ids if (abs(float(ph[d][c]))>=8 if c=="net_charge_pH7" else float(ph[d][c])>=thr))
    a,b=f(sorted(surv)),f(ctl)
    orr,p=fisher_exact([[a,len(surv)-a],[b,NCTL-b]])
    print(f"  {lab:22} survivors {a:3d}/{len(surv):3d}   controls {b:3d}/{NCTL}   Fisher p={p:.3f}")
    res.setdefault("flags",{})[lab]={"surv":a,"n_surv":len(surv),"ctl":b,"n_ctl":NCTL,"p":float(p)}
json.dump(res,open(f"{ROOT}/work/physics/partB_stats.json","w"),indent=1)
print("\nwrote partB_stats.json, partB_controls.json")
