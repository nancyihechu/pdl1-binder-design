#!/usr/bin/env python
"""JOB 4: does the child's movement on the PARENT'S OWN FAILING LEG exceed scorer noise?
Native parent values come from the per-set physics/scoring tables, matched to the leg.
Band = Job 3's measured re-score |delta| on both-pass designs (median / p90 / max),
and 7B's 10%-flip margin of 0.604 on af3_min_ipae for contrast."""
import csv, json, statistics as st, collections
ROOT="/path/to/PROJECT5"
TH3=dict(af3_min_ipae=1.5, af3_ptm=80.0, af3_rmsd=2.5)
TH2=dict(af2_plddt=80.0, af2_pae=10.0, af2_rmsd=1.0)
SIGN=dict(af3_min_ipae=-1, af3_ptm=+1, af3_rmsd=-1, af2_plddt=+1, af2_pae=-1, af2_rmsd=-1)
CH=dict(af3_min_ipae="af3_min_ipae", af3_ptm="af3_ptm", af3_rmsd="af3_rmsd",
        af2_plddt="af2_binder_plddt", af2_pae="af2_pae_interaction", af2_rmsd="af2_binder_rmsd")
J3=dict(af3_min_ipae=(0.025,0.0805,0.28), af3_ptm=(0.0,1.0,2.0), af3_rmsd=(0.2221,0.4976,0.7797),
        af2_plddt=(0.1752,1.5563,58.0745), af2_pae=(0.0855,0.702,18.4099),
        af2_rmsd=(0.013,0.186,8.71))

# native parent values for the 288 set-(e) representatives
P={}
for r in csv.DictReader(open(f"{ROOT}/work/physics/sets_physics.csv")):
    if r["set"] in ("B","C","D"):
        P.setdefault(r["design_id"], {})
REP={}
for r in csv.DictReader(open(f"{ROOT}/work/job4/representatives.csv")):
    REP[r["design_id"]]=r
# designs_long + binder_rmsd + af2_metrics_all give the native six legs for any campaign design
DL={r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/runs/campaign/analysis/designs_long.csv"))}
BR={r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/7c/binder_rmsd.csv"))}
A2={r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/export/af2_metrics_all.csv"))}
NAT={}
for d in REP:
    NAT[d]=dict(af3_min_ipae=float(DL[d]["af3_min_ipae_coi"]), af3_ptm=float(DL[d]["af3_ptm_coi"]),
                af3_rmsd=float(BR[d]["binder_only_bb_rmsd"]),
                af2_plddt=float(A2[d]["af2_binder_plddt"]), af2_pae=float(A2[d]["af2_pae_interaction"]),
                af2_rmsd=float(A2[d]["af2_binder_rmsd_self"]))
K=list(csv.DictReader(open(f"{ROOT}/work/j46/job4_children.csv")))
f=lambda v: None if v in ("","None",None) else float(v)
print(f"parents with native six legs: {len(NAT)}/{len(REP)}")

print("\n=== movement on the PARENT'S OWN WORST (failing) leg, child minus parent ===")
print("    sign normalised so POSITIVE = toward passing")
hdr=(f"{'worst leg':14s} {'kids':>5} {'med delta':>10} {'mean':>9} {'%better':>8} "
     f"{'% crossing':>10} {'J3 p90|d|':>9} {'med>J3p90':>10}")
print(hdr)
summ={}
g=collections.defaultdict(list)
for k in K:
    p=k["parent"]; leg=REP[p]["worst_leg"]; g[leg].append(k)
for leg in sorted(g, key=lambda x:-len(g[x])):
    kk=g[leg]; ds=[]; cross=0
    for k in kk:
        v=f(k[CH[leg]])
        if v is None: continue
        ds.append(SIGN[leg]*(v-NAT[k["parent"]][leg]))
        th=(TH3|TH2)[leg]
        cross += int((v<=th) if SIGN[leg]<0 else (v>=th))
    med=st.median(ds); j3=J3[leg][1]
    print(f"{leg:14s} {len(ds):5d} {med:+10.4f} {sum(ds)/len(ds):+9.4f} "
          f"{100*sum(1 for x in ds if x>0)/len(ds):7.1f}% {100*cross/len(ds):9.1f}% "
          f"{j3:9.4f} {'YES' if abs(med)>j3 else 'no':>10}")
    summ[leg]=dict(kids=len(ds), median_delta=round(med,5), mean_delta=round(sum(ds)/len(ds),5),
        pct_better=round(100*sum(1 for x in ds if x>0)/len(ds),2),
        pct_crossing_that_leg=round(100*cross/len(ds),2),
        j3_p90_abs=j3, median_exceeds_j3_p90=bool(abs(med)>j3))
print("\n  7B's 10%-flip band on af3_min_ipae was 0.604, fitted on the WHOLE campaign;")
print("  Job 3 measured p90|d| = 0.0805 on both-pass designs. Both are quoted below.")
b=summ.get("af3_min_ipae")
if b: print(f"  af3_min_ipae: median improvement {b['median_delta']:+.4f}  "
            f"vs Job3 p90 0.0805 -> {'EXCEEDS' if abs(b['median_delta'])>0.0805 else 'within'};"
            f"  vs 7B 0.604 -> {'EXCEEDS' if abs(b['median_delta'])>0.604 else 'within'}")
json.dump(summ, open(f"{ROOT}/work/j46/job4_noise.json","w"), indent=1)
print("\nwrote work/j46/job4_noise.json")
