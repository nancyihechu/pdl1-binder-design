#!/usr/bin/env python
"""JOB 2: does partial diffusion beat plain re-scoring?

Both arms are put on the SAME pass definition -- the headline AF3 filter with the
BINDER-ONLY RMSD leg (the repo's own ppi criterion, 7C item 1):
    min_ipae_coi <= 1.5  AND  ptm_coi >= 80  AND  target-aligned binder-only bb RMSD <= 2.5
The RMSD leg is recomputed from CIF pairs for every draw in both arms, because the
pipeline never emits it under C_CRDGRP group 1 (6A.2c).

Arm A (refinement, 7A): 618 near-miss parents x 6 partial-diffusion children.
Arm B (control, Job 2): 1,028 near-miss parents x 6 plain AF3 re-scores, no diffusion.
Headline comparison is PAIRED on the parents present in both arms.
"""
import json, csv, glob, math
from collections import defaultdict

MINIPAE, PTM, RMSD = 1.5, 80.0, 2.5
def passes(mi, pt, rm):
    return (mi <= MINIPAE) and (pt >= PTM) and (rm <= RMSD)

def wilson(k, n, z=1.96):
    if n == 0: return (float('nan'),)*2
    p = k/n; d = 1+z*z/n
    c = (p+z*z/(2*n))/d; h = z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return (c-h, c+h)

# ---------- Arm B: the re-score control ----------
rm_b = {}
for line in open("work/job2/rmsd/all.jsonl"):
    r = json.loads(line)
    if r["ok"]: rm_b[r["_key"]] = r["binder_only_bb_rmsd"]

drawsB = defaultdict(list)       # parent -> [pass bool per seed]
seed_rows = defaultdict(int)
for s in (70001,70002,70003,70004,70005,70006):
    merged = f"runs/job2/seed{s}/evaluation_metrics/per_example_metrics.csv"
    # the dependent concat job, where it has already run, merges the per-task CSVs into
    # per_example_metrics.csv; where it is still pending the per-task files are what exist.
    files = [merged] if glob.glob(merged) else glob.glob(
        f"runs/job2/seed{s}/evaluation_metrics/per_example_metrics_job*.csv")
    for f in files:
        for r in csv.DictReader(open(f)):
            ex = r["example_id"]
            did = "_".join(ex.split("_")[:-1])
            key = f"{s}|{did}"
            if key not in rm_b: continue
            try:
                mi = float(r["oracle_ppi.min_ipae_coi"]); pt = float(r["oracle_ppi.ptm_coi"])
            except (ValueError, KeyError): continue
            drawsB[did].append(passes(mi, pt, rm_b[key]))
            seed_rows[s] += 1
print("=== ARM B (re-score control) ===")
for s in sorted(seed_rows): print(f"  seed {s}: {seed_rows[s]} scored")
nB = sum(len(v) for v in drawsB.values())
print(f"  parents {len(drawsB)}  draws {nB}")

# ---------- Arm A: partial-diffusion children ----------
rm_a = {}
for line in open("work/job2/krmsd/all.jsonl"):
    r = json.loads(line)
    if r["ok"]: rm_a[r["_key"]] = r["binder_only_bb_rmsd"]
drawsA = defaultdict(list)
for r in csv.DictReader(open("runs/pd/crossover_children.csv")):
    key = f"{r['run']}|{r['child_id']}"
    if key not in rm_a: continue
    drawsA[r["parent_id"]].append(
        passes(float(r["af3_min_ipae_coi"]), float(r["af3_ptm_coi"]), rm_a[key]))
nA = sum(len(v) for v in drawsA.values())
print("=== ARM A (partial diffusion) ===")
print(f"  parents {len(drawsA)}  draws {nA}")

def summarise(tag, draws):
    par6 = {k:v for k,v in draws.items() if len(v) == 6}
    k = sum(1 for v in par6.values() if any(v)); n = len(par6)
    lo,hi = wilson(k,n)
    dk = sum(sum(v) for v in draws.values()); dn = sum(len(v) for v in draws.values())
    dlo,dhi = wilson(dk,dn)
    print(f"\n{tag}")
    print(f"  parents with all 6 draws : {n}")
    print(f"  P(>=1 of 6 passes)       : {k}/{n} = {100*k/n:.1f} %   CI {100*lo:.1f}-{100*hi:.1f}")
    print(f"  per-draw pass rate       : {dk}/{dn} = {100*dk/dn:.1f} %   CI {100*dlo:.1f}-{100*dhi:.1f}")
    return par6

p6A = summarise("ARM A  partial diffusion, 6 children", drawsA)
p6B = summarise("ARM B  plain re-score, 6 seeds",       drawsB)

# ---------- paired head-to-head ----------
both = sorted(set(p6A) & set(p6B))
a_only = b_only = both_y = neither = 0
for d in both:
    a, b = any(p6A[d]), any(p6B[d])
    if a and b: both_y += 1
    elif a: a_only += 1
    elif b: b_only += 1
    else: neither += 1
print(f"\n=== PAIRED, same parents in both arms: n = {len(both)} ===")
print(f"  both arms cross over      : {both_y}")
print(f"  diffusion only            : {a_only}")
print(f"  re-score only             : {b_only}")
print(f"  neither                   : {neither}")
ka = both_y + a_only; kb = both_y + b_only
print(f"  diffusion P(>=1/6) : {ka}/{len(both)} = {100*ka/len(both):.1f} %")
print(f"  re-score  P(>=1/6) : {kb}/{len(both)} = {100*kb/len(both):.1f} %")
disc = a_only + b_only
if disc:
    chi2 = (abs(a_only-b_only)-1)**2/disc          # McNemar, continuity-corrected
    # exact two-sided binomial on the discordant pairs
    p_ex = 2*sum(math.comb(disc,i) for i in range(0,min(a_only,b_only)+1))/2**disc
    p_ex = min(1.0, p_ex)
    print(f"  McNemar chi2 = {chi2:.3f}  (df 1)   exact two-sided p = {p_ex:.3g}")
    print(f"  discordant pairs: {disc}  ({a_only} favour diffusion, {b_only} favour re-score)")

# paired per-draw difference
da = sum(sum(p6A[d]) for d in both); db = sum(sum(p6B[d]) for d in both)
print(f"  per-draw, same parents: diffusion {da}/{6*len(both)} = {100*da/(6*len(both)):.1f} %"
      f"   re-score {db}/{6*len(both)} = {100*db/(6*len(both)):.1f} %")

json.dump({"armA_parents":len(drawsA),"armA_draws":nA,"armB_parents":len(drawsB),
           "armB_draws":nB,"paired_n":len(both),"both":both_y,"diffusion_only":a_only,
           "rescore_only":b_only,"neither":neither},
          open("work/job2/control_summary.json","w"), indent=1)
