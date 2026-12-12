#!/usr/bin/env python
"""7A's 3,708 children re-read on the HEADLINE filter: the binder-only AF3 RMSD leg
(Job 2's recomputation, work/job2/krmsd/all.jsonl) plus the AF2 filter (Job 1).
7A itself used the whole-complex RMSD leg, so these numbers are lower than 7A's."""
import csv, json, collections
import numpy as np
from scipy import stats
ROOT="/path/to/PROJECT5"
BR={}
for ln in open(f"{ROOT}/work/job2/krmsd/all.jsonl"):
    d=json.loads(ln); BR[d["_key"]]=d
A2={r["child"]: r for r in csv.DictReader(open(f"{ROOT}/work/job1/children_af2.csv"))}
R=list(csv.DictReader(open(f"{ROOT}/runs/pd/crossover_children.csv")))
per=collections.defaultdict(lambda: dict(n=0, af3=0, both=0, noaf2=0))
pl=collections.defaultdict(set); pall=set()
for r in R:
    f=r["run"]; p=per[f]; p["n"]+=1; pall.add(r["parent_id"])
    b=BR.get(f+"|"+r["child_id"])
    if b is None or not b["ok"]: continue
    ok3=(float(r["af3_min_ipae_coi"])<=1.5 and float(r["af3_ptm_coi"])>=80
         and b["binder_only_bb_rmsd"]<=2.5)
    if not ok3: continue
    p["af3"]+=1
    a=A2.get(f+"__"+r["child_id"])
    if a is None: p["noaf2"]+=1; continue
    if a["af2_pass"]=="1":
        p["both"]+=1; pl[f].add(r["parent_id"])
ks=sorted(per); out={}
print("7A's 3,708 children, HEADLINE binder-only AF3 leg + AF2 filter")
print(f"{'f':>5} {'kids':>5} {'AF3':>5} {'BOTH':>5} {'child both %':>13} "
      f"{'AF3 pass, no AF2':>17} {'parents >=1 both':>17}")
tot=dict(n=0,af3=0,both=0,noaf2=0)
for f in ks:
    p=per[f]
    print(f"{f:>5} {p['n']:5d} {p['af3']:5d} {p['both']:5d} {100*p['both']/p['n']:12.1f}% "
          f"{p['noaf2']:17d} {len(pl[f]):17d}")
    out[f]=dict(kids=p["n"], af3=p["af3"], both=p["both"],
                child_both_pct=round(100*p["both"]/p["n"],2),
                af3_pass_no_af2=p["noaf2"], parents_with_both=len(pl[f]))
    for k in tot: tot[k]+=p[k]
u=set().union(*pl.values()) if pl else set()
print(f"{'all':>5} {tot['n']:5d} {tot['af3']:5d} {tot['both']:5d} {100*tot['both']/tot['n']:12.1f}% "
      f"{tot['noaf2']:17d} {len(u):17d}")
print(f"\nparents with >=1 both-pass child, union over f: {len(u)}/{len(pall)} = {100*len(u)/len(pall):.1f}%")
kk=np.array([per[f]["both"] for f in ks]); nn=np.array([per[f]["n"] for f in ks]); x=np.arange(len(ks))
pbar=kk.sum()/nn.sum(); Eb=(nn*x).sum()/nn.sum()
z=((kk*x).sum()-pbar*(nn*x).sum())/(pbar*(1-pbar)*(nn*(x-Eb)**2).sum())**0.5
pv=2*stats.norm.sf(abs(z))
print(f"Cochran-Armitage trend of child both-pass with f: z={z:+.3f}  p={pv:.3g}")
out["trend"]=dict(z=round(float(z),4), p=float(pv))
out["union"]=dict(parents=len(pall), with_both=len(u),
                  pct=round(100*len(u)/len(pall),2), total_kids=tot["n"],
                  total_both=tot["both"], pct_kids=round(100*tot["both"]/tot["n"],2))
json.dump(out, open(f"{ROOT}/work/j46/sevenA_perf.json","w"), indent=1)
print("wrote work/j46/sevenA_perf.json")
