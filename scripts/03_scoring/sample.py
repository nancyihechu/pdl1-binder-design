"""Sample 100 of the 1,931 both-pass designs, stratified by cell x margin-to-threshold.

Margin: each leg's distance to its own threshold, expressed as a FRACTION of that leg's
threshold so the three legs are commensurable, then the MINIMUM over the six legs
(3 AF3 + 3 AF2) -- i.e. how close the design sits to failing *anything*. Stratify within
cell into margin tertiles -> 9 x 3 = 27 strata. 100 = 3*27 + 19, so every stratum gets 3
and the 19 largest get a 4th. Within a stratum, rows are sorted by margin and sampled at
evenly spaced positions INCLUDING BOTH ENDS, so the extremes are in by construction, not
by luck. No RNG anywhere: the sample is reproducible from this script alone.
"""
import csv, json
import numpy as np

SP="/tmp/scratch"
af3=set(json.load(open("work/8c/set_ppi2778.json")))
old_af2={r["design_id"] for r in csv.DictReader(open(f"{SP}/af2_prev.csv")) if r["af2_pass"]=="1"}
both=sorted(af3 & old_af2)
print("both-pass set (the 1,931 that gave 177 folds):", len(both))

d3={r["design_id"]:r for r in csv.DictReader(open("runs/campaign/analysis/designs_long.csv"))}
bo={r["design_id"]:float(r["binder_only_bb_rmsd"]) for r in csv.DictReader(open("work/7c/binder_rmsd.csv"))}
a2={r["design_id"]:r for r in csv.DictReader(open(f"{SP}/af2_prev.csv"))}

rows=[]
for d in both:
    r3,r2=d3[d],a2[d]
    legs=[
        (1.5   - float(r3["af3_min_ipae_coi"]))/1.5,     # max leg
        (float(r3["af3_ptm_coi"]) - 80.0)/80.0,          # min leg
        (2.5   - bo[d])/2.5,                             # max leg
        (float(r2["af2_binder_plddt"]) - 80.0)/80.0,     # min leg
        (10.0  - float(r2["af2_pae_interaction"]))/10.0, # max leg
        (1.0   - float(r2["af2_binder_rmsd_self"]))/1.0, # max leg
    ]
    rows.append(dict(design_id=d, cell=r3["cell"], margin=min(legs)))
assert all(r["margin"]>=0 for r in rows), "a both-pass design has a negative margin"

cells=sorted({r["cell"] for r in rows})
strata={}
for cl in cells:
    sub=sorted([r for r in rows if r["cell"]==cl], key=lambda x:x["margin"])
    q=np.quantile([r["margin"] for r in sub],[1/3,2/3])
    for band,lo,hi in [("near",-1,q[0]),("mid",q[0],q[1]),("far",q[1],1e9)]:
        strata[(cl,band)]=[r for r in sub if lo<r["margin"]<=hi] or []
    # guard: put anything dropped by the <= boundary into 'near'
    got={id(r) for s in [strata[(cl,b)] for b in ("near","mid","far")] for r in s}
    strata[(cl,"near")] = sorted(strata[(cl,"near")]+[r for r in sub if id(r) not in got],
                                 key=lambda x:x["margin"])
keys=sorted(strata, key=lambda k:(-len(strata[k]), k))
alloc={k:3 for k in keys}
for k in keys[:100-3*len(keys)]: alloc[k]+=1
assert sum(alloc.values())==100, sum(alloc.values())
pick=[]
for k in sorted(strata):
    s=strata[k]; m=alloc[k]
    assert len(s)>=m, f"stratum {k} has only {len(s)} members, need {m}"
    idx=[0] if m==1 else [round(i*(len(s)-1)/(m-1)) for i in range(m)]
    for i in sorted(set(idx)): pick.append(dict(**s[i], band=k[1]))
    # if rounding collided, top up with the next unused rows
    while len([p for p in pick if p["cell"]==k[0] and p["band"]==k[1]])<m:
        used={p["design_id"] for p in pick}
        pick.append(dict(**next(r for r in s if r["design_id"] not in used), band=k[1]))
print("sampled", len(pick), " unique:", len({p['design_id'] for p in pick}))
with open("work/job3/sample.csv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=["design_id","cell","band","margin"]); w.writeheader()
    for p in sorted(pick,key=lambda x:x["design_id"]): w.writerow(p)
json.dump(sorted({p["design_id"] for p in pick}), open("work/job3/sample_ids.json","w"))
import collections
print(" per cell:", dict(collections.Counter(p["cell"] for p in pick)))
print(" per band:", dict(collections.Counter(p["band"] for p in pick)))
mm=[p["margin"] for p in pick]; am=[r["margin"] for r in rows]
print(f" margin sampled {min(mm):.4f}-{max(mm):.4f}  vs population {min(am):.4f}-{max(am):.4f}")
