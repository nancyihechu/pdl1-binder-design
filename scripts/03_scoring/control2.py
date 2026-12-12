import json, csv, glob, math
from collections import defaultdict
MINIPAE,PTM,RMSD=1.5,80.0,2.5
def ok(mi,pt,rm): return (mi<=MINIPAE) and (pt>=PTM) and (rm<=RMSD)
def wilson(k,n,z=1.96):
    if n==0: return (float('nan'),)*2
    p=k/n; d=1+z*z/n; c=(p+z*z/(2*n))/d
    h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return (c-h,c+h)

rm_b={}; rm_a={}
for line in open("work/job2/rmsd/all.jsonl"):
    r=json.loads(line)
    if r["ok"]: rm_b[r["_key"]]=r["binder_only_bb_rmsd"]
for line in open("work/job2/krmsd/all.jsonl"):
    r=json.loads(line)
    if r["ok"]: rm_a[r["_key"]]=r["binder_only_bb_rmsd"]

B=defaultdict(list)
for s in (70001,70002,70003,70004,70005,70006):
    m=f"runs/job2/seed{s}/evaluation_metrics/per_example_metrics.csv"
    fs=[m] if glob.glob(m) else glob.glob(f"runs/job2/seed{s}/evaluation_metrics/per_example_metrics_job*.csv")
    for f in fs:
        for r in csv.DictReader(open(f)):
            did="_".join(r["example_id"].split("_")[:-1]); k=f"{s}|{did}"
            if k not in rm_b: continue
            try: mi=float(r["oracle_ppi.min_ipae_coi"]); pt=float(r["oracle_ppi.ptm_coi"])
            except (ValueError,KeyError): continue
            B[did].append(ok(mi,pt,rm_b[k]))
A=defaultdict(list); failed_leg={}
for r in csv.DictReader(open("runs/pd/crossover_children.csv")):
    k=f"{r['run']}|{r['child_id']}"
    if k not in rm_a: continue
    A[r["parent_id"]].append(ok(float(r["af3_min_ipae_coi"]),float(r["af3_ptm_coi"]),rm_a[k]))

# which leg each parent originally failed (from the 7C recalibrated near-miss file)
leg={}; cell={}
for r in csv.DictReader(open("runs/campaign/analysis/near_misses_7c.csv")):
    leg[r["design_id"]]=r["failed_criterion"]
    cell[r["design_id"]]=r.get("cell","?")

A6={k:v for k,v in A.items() if len(v)==6}; B6={k:v for k,v in B.items() if len(v)==6}
both=sorted(set(A6)&set(B6))
print("=== PAIRED n =",len(both),"===")
print("\nBY THE LEG THE PARENT FAILED (paired parents only)")
print(f"{'leg':<16}{'n':>5}{'diffusion':>12}{'re-score':>11}{'diff-only':>11}{'resc-only':>11}")
g=defaultdict(list)
for d in both: g[leg.get(d,'?')].append(d)
for L,ds in sorted(g.items(), key=lambda x:-len(x[1])):
    a=sum(1 for d in ds if any(A6[d])); b=sum(1 for d in ds if any(B6[d]))
    ao=sum(1 for d in ds if any(A6[d]) and not any(B6[d]))
    bo=sum(1 for d in ds if any(B6[d]) and not any(A6[d]))
    print(f"{L:<16}{len(ds):>5}{100*a/len(ds):>11.1f}%{100*b/len(ds):>10.1f}%{ao:>11}{bo:>11}")

print("\nPER-DRAW, paired parents, by leg")
for L,ds in sorted(g.items(), key=lambda x:-len(x[1])):
    da=sum(sum(A6[d]) for d in ds); db=sum(sum(B6[d]) for d in ds); n=6*len(ds)
    print(f"  {L:<14} diffusion {100*da/n:5.1f}%   re-score {100*db/n:5.1f}%   ratio {da/db if db else float('nan'):.2f}x")

# how many re-score draws pass per parent -> distribution
print("\nDISTRIBUTION of passing draws out of 6 (paired parents)")
print(f"{'passes/6':>9}{'diffusion':>12}{'re-score':>11}")
for i in range(7):
    print(f"{i:>9}{sum(1 for d in both if sum(A6[d])==i):>12}{sum(1 for d in both if sum(B6[d])==i):>11}")

# full 1,028 arm-B view, and the 7B reconciliation
k=sum(1 for v in B6.values() if any(v)); n=len(B6)
pdraw=sum(sum(v) for v in B6.values())/(6*n)
print(f"\n=== ARM B over all {n} parents with 6 draws ===")
print(f"  per-draw pass rate p = {100*pdraw:.1f} %")
print(f"  predicted P(>=1 of 6) from independent draws at p: {100*(1-(1-pdraw)**6):.1f} %")
print(f"  observed  P(>=1 of 6)                            : {100*k/n:.1f} %")
print("  (observed below predicted => draws are POSITIVELY correlated within a parent,")
print("   i.e. a design's score is a property of the design, not six free coin flips)")
