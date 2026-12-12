#!/usr/bin/env python
"""Partial-diffusion crossover analysis: do near-miss PARENTS produce CHILDREN that pass?
Children are matched to parents by the parent design_id embedded in the child's example_id.
Uses the same user filter and the same near-miss rule as 6D. Numbers come only from
per_example_metrics.csv files the pipeline wrote.
"""
import csv, glob, json, os, sys, re
import numpy as np

ROOT="/path/to/PROJECT5"
TH=[("min_ipae_coi","af3_min_ipae_coi","max",1.5),
    ("ptm_coi","af3_ptm_coi","min",80.0),
    ("rmsd","rmsd","max",2.5)]
RAW={"af3_min_ipae_coi":"oracle_ppi.min_ipae_coi","af3_ptm_coi":"oracle_ppi.ptm_coi",
     "rmsd":"refolded_backbone_rmsd.rmsd","af3_plddt_coi":"oracle_ppi.plddt_coi",
     "af3_ipae_coi":"oracle_ppi.ipae_coi","af3_overall_iptm":"oracle_ppi.overall_iptm",
     "hotspot_obedience":"hotspot_obedience.hotspot_obedience",
     "pre_oracle_pass":"pre_oracle_pass"}
def fnum(v):
    v=("" if v is None else str(v)).strip()
    if v in ("","nan","None"): return np.nan
    try: return float(v)
    except ValueError: return np.nan
def verdict(d):
    legs={n:(d[c]<=t if dr=="max" else d[c]>=t) for n,c,dr,t in TH}
    nf=sum(1 for v in legs.values() if not v)
    return ("pass" if nf==0 else "fail"), nf, ([k for k,v in legs.items() if not v][0] if nf==1 else "")

parents={r["design_id"]:r for r in csv.DictReader(open(f"{ROOT}/runs/campaign/analysis/near_misses.csv"))}
print(f"near-miss parents: {len(parents)}", file=sys.stderr)

runs=sys.argv[1:]
kids=[]
for run in runs:
    f_label=os.path.basename(run.rstrip("/"))
    for p in glob.glob(f"{run}/inference_metrics/per_example_metrics.csv"):
        for r in csv.DictReader(open(p)):
            d={k:fnum(r.get(v)) for k,v in RAW.items()}
            eid=r["example_id"]
            m=re.match(r"(pdl1_\d+_\d+_\w+?_\d+_job\d+)", eid)
            pid=m.group(1) if m else eid
            v,nf,fc=verdict(d)
            kids.append(dict(run=f_label,child_id=eid,parent_id=pid,verdict=v,
                             n_failed=nf,failed=fc,seed=r.get("seed",""),**d))
print(f"children loaded: {len(kids)}", file=sys.stderr)
matched=[k for k in kids if k["parent_id"] in parents]
print(f"children matched to a near-miss parent: {len(matched)}", file=sys.stderr)
unmatched=sorted({k["parent_id"] for k in kids if k["parent_id"] not in parents})[:5]
if unmatched: print(f"UNMATCHED parent ids (first 5): {unmatched}", file=sys.stderr)

print("="*100)
print("CROSSOVER: near-miss parents -> children that PASS the user filter")
print("="*100)
runs_seen=sorted({k["run"] for k in matched})
hdr=f"{'run':22}{'children':>10}{'parents':>9}{'child pass':>12}{'child pass %':>14}{'parents w/ >=1 pass':>21}{'parent %':>10}"
print(hdr); print("-"*len(hdr))
for run in runs_seen:
    sub=[k for k in matched if k["run"]==run]
    ps={k["parent_id"] for k in sub}
    cp=sum(1 for k in sub if k["verdict"]=="pass")
    pw={k["parent_id"] for k in sub if k["verdict"]=="pass"}
    print(f"{run:22}{len(sub):10}{len(ps):9}{cp:12}{cp/max(len(sub),1)*100:13.1f}%{len(pw):21}{len(pw)/max(len(ps),1)*100:9.1f}%")
print("-"*len(hdr))
allp={k["parent_id"] for k in matched}
anyp={k["parent_id"] for k in matched if k["verdict"]=="pass"}
cp=sum(1 for k in matched if k["verdict"]=="pass")
print(f"{'ANY f (union)':22}{len(matched):10}{len(allp):9}{cp:12}{cp/max(len(matched),1)*100:13.1f}%{len(anyp):21}{len(anyp)/max(len(allp),1)*100:9.1f}%")

print()
print("crossover by the leg the PARENT failed:")
h2=f"{'parent failed leg':20}{'parents':>9}{'crossed over':>14}{'rate':>9}"
print(h2); print("-"*len(h2))
for leg in ["min_ipae_coi","ptm_coi","rmsd"]:
    pl={pid for pid in allp if parents[pid]["failed_criterion"]==leg}
    cr={pid for pid in anyp if parents[pid]["failed_criterion"]==leg}
    print(f"{leg:20}{len(pl):9}{len(cr):14}{len(cr)/max(len(pl),1)*100:8.1f}%")

print()
print("crossover by length bin and guidance (union over f):")
h3=f"{'cell':18}{'parents':>9}{'crossed':>9}{'rate':>9}"
print(h3); print("-"*len(h3))
cells=sorted({parents[p]["cell"] for p in allp})
for c in cells:
    pl={p for p in allp if parents[p]["cell"]==c}
    cr={p for p in anyp if parents[p]["cell"]==c}
    print(f"{c:18}{len(pl):9}{len(cr):9}{len(cr)/max(len(pl),1)*100:8.1f}%")

print()
print("did the failing metric actually move? (child minus parent, on the parent's failing leg)")
h4=f"{'run':22}{'leg':16}{'n':>7}{'mean delta':>12}{'median delta':>14}{'improved':>10}"
print(h4); print("-"*len(h4))
for run in runs_seen:
    for leg,col,dr,t in TH:
        sub=[k for k in matched if k["run"]==run and parents[k["parent_id"]]["failed_criterion"]==leg]
        if not sub: continue
        d=np.array([k[col]-fnum(parents[k["parent_id"]][col]) for k in sub])
        d=d[~np.isnan(d)]
        if not len(d): continue
        better=(d<0).sum() if dr=="max" else (d>0).sum()
        print(f"{run:22}{leg:16}{len(d):7}{d.mean():12.3f}{np.median(d):14.3f}{better/len(d)*100:9.1f}%")

# write the crossover manifest
out=f"{ROOT}/runs/pd/crossover_children.csv"
cols=["run","child_id","parent_id","verdict","n_failed","failed","seed"]+list(RAW.keys())
with open(out,"w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); w.writeheader()
    for k in sorted(matched,key=lambda k:(k["run"],k["parent_id"])): w.writerow(k)
print(f"\nWROTE {out} ({len(matched)} children)")
