#!/usr/bin/env python
"""PHASE 7B: AF3 scoring noise. Compares the campaign score of 100 designs against an
independent re-score of the SAME structures with a pinned, different AF3 diffusion seed.
Every number comes from per_example_metrics.csv files the pipeline wrote."""
import csv, re, sys, json
import numpy as np
from scipy import stats

ROOT="/path/to/PROJECT5"
CRIT=[("min_ipae_coi","af3_min_ipae_coi","oracle_ppi.min_ipae_coi","max",1.5,0.255),
      ("ptm_coi",     "af3_ptm_coi",     "oracle_ppi.ptm_coi",     "min",80.0,1.0),
      ("rmsd",        "rmsd",            "refolded_backbone_rmsd.rmsd","max",2.5,1.163)]
f=lambda v: float(v) if v not in ("","nan",None) else np.nan

orig={r["design_id"]:r for r in csv.DictReader(open(f"{ROOT}/work/7b/sample.csv"))}
rep={}
for r in csv.DictReader(open(f"{ROOT}/runs/7b_rescore_a100/evaluation_metrics/per_example_metrics.csv")):
    eid=r["example_id"]
    m=re.match(r"(pdl1_\d+_\d+_\w+?_\d+_job\d+)",eid)
    key=m.group(1) if m else eid
    rep[key]=r
print(f"originals: {len(orig)}   repeats: {len(rep)}", file=sys.stderr)
both=sorted(set(orig)&set(rep))
print(f"matched pairs: {len(both)}", file=sys.stderr)
missing=sorted(set(orig)-set(rep))
if missing: print(f"UNMATCHED ({len(missing)}): {missing[:5]}", file=sys.stderr)

def verdict(d):
    legs={n:(d[n]<=t if dr=="max" else d[n]>=t) for n,_,_,dr,t,_ in CRIT}
    nf=sum(1 for v in legs.values() if not v)
    if nf==0: return "pass",""
    fc=[k for k,v in legs.items() if not v][0] if nf==1 else ""
    return ("near_miss" if nf==1 and _nm(fc,d[fc]) else "fail"), fc
def _nm(leg,val):
    for n,_,_,dr,t,b in CRIT:
        if n==leg:
            return val<=t+b if dr=="max" else val>=t-b
    return False

O={n:np.array([f(orig[k][c]) for k in both]) for n,c,_,_,_,_ in CRIT}
Rp={n:np.array([f(rep[k][rc]) for k in both]) for n,_,rc,_,_,_ in CRIT}

print("="*104)
print("1) SPREAD OF REPEAT MINUS ORIGINAL  (same structures, AF3 seed 7777 vs campaign's random seed)")
print("="*104)
h=f"{'metric':16}{'n':>5}{'mean d':>9}{'median d':>10}{'SD d':>9}{'IQR d':>9}{'|d| median':>12}{'|d| p90':>9}{'max|d|':>9}"
print(h); print("-"*len(h))
for n,_,_,_,_,_ in CRIT:
    d=Rp[n]-O[n]; d=d[~np.isnan(d)]
    print(f"{n:16}{len(d):5}{d.mean():9.3f}{np.median(d):10.3f}{d.std(ddof=1):9.3f}"
          f"{np.subtract(*np.percentile(d,[75,25])):9.3f}{np.median(np.abs(d)):12.3f}"
          f"{np.percentile(np.abs(d),90):9.3f}{np.abs(d).max():9.3f}")
print()
print("correlation + exact-repeat check:")
for n,_,_,_,_,_ in CRIT:
    o,r=O[n],Rp[n]; m=~(np.isnan(o)|np.isnan(r))
    sr=stats.spearmanr(o[m],r[m]); pr=stats.pearsonr(o[m],r[m])
    ident=(o[m]==r[m]).sum()
    print(f"  {n:16} Spearman {sr.statistic:+.4f}  Pearson {pr.statistic:+.4f}   identical values: {ident}/{m.sum()}")

print()
print("="*104)
print("2) VERDICT CHANGES")
print("="*104)
vo,vr=[],[]
for k in both:
    do={n:f(orig[k][c]) for n,c,_,_,_,_ in CRIT}
    dr={n:f(rep[k][rc]) for n,_,rc,_,_,_ in CRIT}
    vo.append(verdict(do)[0]); vr.append(verdict(dr)[0])
vo,vr=np.array(vo),np.array(vr)
# sanity: recomputed original verdict must match the stored 6D verdict
stored=np.array([orig[k]["verdict"] for k in both])
print(f"  recomputed original verdict matches stored 6D verdict: {(vo==stored).sum()}/{len(both)}")
V=["pass","near_miss","fail"]
print(f"\n  confusion (rows = original, cols = repeat):")
print(f"    {'':12}" + "".join(f"{c:>11}" for c in V) + f"{'total':>9}")
for a in V:
    row=f"    {a:12}"
    for b in V: row+=f"{int(((vo==a)&(vr==b)).sum()):11}"
    print(row+f"{int((vo==a).sum()):9}")
chg=int((vo!=vr).sum())
print(f"\n  designs changing verdict: {chg}/{len(both)} = {chg/len(both)*100:.0f}%")
# the decision that matters: pass/not-pass
po,pr_=(vo=="pass"),(vr=="pass")
print(f"  changing PASS <-> NOT-PASS: {int((po!=pr_).sum())}/{len(both)} = {(po!=pr_).mean()*100:.0f}%"
      f"   (pass->notpass {int((po&~pr_).sum())}, notpass->pass {int((~po&pr_).sum())})")
for v in V:
    m=vo==v
    if m.sum(): print(f"    originals that were {v:10}: {int((vr[m]!=v).sum())}/{int(m.sum())} changed"
                      f"  -> " + ", ".join(f"{b}:{int((vr[m]==b).sum())}" for b in V))

print()
print("="*104)
print("3) IS THE NOISE BIGGER NEAR THE THRESHOLD?")
print("="*104)
for n,_,_,dr,t,_ in CRIT:
    o,r=O[n],Rp[n]; m=~(np.isnan(o)|np.isnan(r)); o,r=o[m],r[m]
    d=np.abs(r-o); dist=np.abs(o-t)
    q=np.percentile(dist,[33.3,66.7])
    lab=["near (closest 1/3)","middle","far (furthest 1/3)"]
    grp=np.digitize(dist,q)
    print(f"  {n}  (threshold {dr} {t})")
    for i,l in enumerate(lab):
        s=d[grp==i]
        if len(s): print(f"    {l:22} n={len(s):3}  median |d| {np.median(s):8.3f}  SD d {(r-o)[grp==i].std(ddof=1):8.3f}")
    rho=stats.spearmanr(dist,d)
    print(f"    Spearman(|distance from threshold|, |delta|) = {rho.statistic:+.3f}  p={rho.pvalue:.3f}")

print()
print("="*104)
print("4) WERE THE 6D NEAR-MISS BANDS TOO WIDE, TOO NARROW, OR ABOUT RIGHT?")
print("="*104)
print("  A band's job: contain the designs that a re-score could plausibly flip across the line.")
print("  So compare each band width to the measured noise on that metric.")
hh=f"{'metric':16}{'6D band':>10}{'noise SD':>10}{'band/SD':>9}{'|d| median':>12}{'P(|d|>band)':>13}"
print(hh); print("-"*len(hh))
rows=[]
for n,_,_,dr,t,b in CRIT:
    d=(Rp[n]-O[n]); d=d[~np.isnan(d)]
    sd=d.std(ddof=1); pex=(np.abs(d)>b).mean()
    print(f"{n:16}{b:10.3f}{sd:10.3f}{b/sd if sd else np.nan:9.2f}{np.median(np.abs(d)):12.3f}{pex*100:12.0f}%")
    rows.append((n,b,sd,pex))
print()
print("  margin at which a just-failing design has a given chance of passing on a re-score")
print("  (empirical, from the measured one-sided delta distribution):")
for n,_,_,dr,t,b in CRIT:
    d=(Rp[n]-O[n]); d=d[~np.isnan(d)]
    # for a 'max' metric a failing design passes if delta < -margin
    one = -d if dr=="max" else d       # improvement magnitude, positive = toward passing
    for p in [50,25,10]:
        mg=np.percentile(one,100-p)
        print(f"    {n:16} P(flip)={p:3}%  needs margin <= {mg:8.3f}   (6D band was {b:.3f})")
json.dump({n:{"band":b,"noise_sd":float(sd),"p_abs_d_gt_band":float(pex)} for n,b,sd,pex in rows},
          open(f"{ROOT}/runs/7b_rescore_a100/noise_summary.json","w"),indent=2)
# write the paired table
with open(f"{ROOT}/runs/7b_rescore_a100/paired.csv","w",newline="") as fh:
    w=csv.writer(fh)
    w.writerow(["design_id","cell","verdict_orig","verdict_repeat"]+
               [f"{n}_orig" for n,_,_,_,_,_ in CRIT]+[f"{n}_repeat" for n,_,_,_,_,_ in CRIT])
    for i,k in enumerate(both):
        w.writerow([k,orig[k]["cell"],vo[i],vr[i]]+
                   [O[n][i] for n,_,_,_,_,_ in CRIT]+[Rp[n][i] for n,_,_,_,_,_ in CRIT])
print(f"\nWROTE {ROOT}/runs/7b_rescore_a100/paired.csv and noise_summary.json")
