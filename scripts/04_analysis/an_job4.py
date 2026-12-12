#!/usr/bin/env python
"""JOB 4 analysis: 1,728 children (f=0.7) of the 288 set-(e) fold representatives,
both scorers.  Parent failing legs come from work/job4/representatives.csv, whose
columns af3_*/af2_* are SIGNED MARGINS IN IQRs (positive = passing), per
work/job4/pick_reps_spread.py."""
import csv, json, collections, math
ROOT="/path/to/PROJECT5"
LEGS=["af3_min_ipae","af3_ptm","af3_rmsd","af2_plddt","af2_pae","af2_rmsd"]
P={}
for r in csv.DictReader(open(f"{ROOT}/work/job4/representatives.csv")):
    fail=[l for l in LEGS if float(r[l])<0]
    P[r["design_id"]]=dict(cell=r["cell"], fold=r["fold"], side=r["side"],
        worst_leg=r["worst_leg"], worst=float(r["worst_margin_iqr"]),
        fail_legs=fail, n_fail=len(fail),
        scorer=("AF3" if r["worst_leg"].startswith("af3") else "AF2"))
K=list(csv.DictReader(open(f"{ROOT}/work/j46/job4_children.csv")))
for k in K: k["b"]=int(k["both_pass"]) if k["both_pass"] not in("","None") else None
assert all(k["parent"] in P for k in K), "unmatched parent"
print(f"children {len(K)}   parents represented {len({k['parent'] for k in K})} of {len(P)}")
print(f"all AF2 scored: {all(k['b'] is not None for k in K)}")

def blk(title, keyfn):
    g=collections.defaultdict(list)
    for k in K: g[keyfn(P[k['parent']])].append(k)
    print(f"\n=== {title} ===")
    print(f"{'group':26s} {'parents':>7} {'kids':>5} {'AF3':>5} {'AF2':>5} {'BOTH':>5} "
          f"{'kid both %':>10} {'parents w/ >=1 both':>20} {'par %':>6}")
    rows=[]
    for key in sorted(g, key=lambda x:-len(g[x])):
        kk=g[key]; pars=sorted({k['parent'] for k in kk})
        both=sum(k['b'] for k in kk)
        pw=sum(1 for p in pars if any(k['b'] for k in kk if k['parent']==p))
        print(f"{str(key):26s} {len(pars):7d} {len(kk):5d} "
              f"{sum(int(k['af3_pass']) for k in kk):5d} {sum(int(k['af2_pass']) for k in kk):5d} "
              f"{both:5d} {100*both/len(kk):9.1f}% {pw:20d} {100*pw/len(pars):5.1f}%")
        rows.append(dict(group=str(key), parents=len(pars), kids=len(kk), both=both,
                         kid_both_pct=round(100*both/len(kk),2), parents_with_pass=pw,
                         parent_pct=round(100*pw/len(pars),2)))
    return rows

out={}
tot_both=sum(k['b'] for k in K)
pars=sorted(P)
pw=sum(1 for p in pars if any(k['b'] for k in K if k['parent']==p))
print(f"\nOVERALL  children both-pass {tot_both}/{len(K)} = {100*tot_both/len(K):.1f}%"
      f"   parents with >=1 both-pass child {pw}/{len(pars)} = {100*pw/len(pars):.1f}%")
print(f"         children AF3 pass {sum(int(k['af3_pass']) for k in K)}"
      f"   AF2 pass {sum(int(k['af2_pass']) for k in K)}")
out["overall"]=dict(kids=len(K), af3=sum(int(k['af3_pass']) for k in K),
                    af2=sum(int(k['af2_pass']) for k in K), both=tot_both,
                    parents=len(pars), parents_with_pass=pw)
out["by_worst_leg"]=blk("by the parent's WORST (failing) leg", lambda p:p["worst_leg"])
out["by_scorer"]=blk("by which SCORER the parent failed", lambda p:p["side"])
out["by_nfail"]=blk("by HOW MANY legs the parent failed", lambda p:f"{p['n_fail']} leg(s)")
out["by_cell"]=blk("by cell", lambda p:p["cell"])
out["by_guidance"]=blk("by guidance", lambda p:p["cell"].split("_")[-1])

# margin dependence: does a parent closer to passing convert more often?
print("\n=== by the parent's worst-leg margin (IQRs below its threshold) ===")
qs=sorted(P, key=lambda d:P[d]["worst"])
n=len(qs); ter=[qs[:n//3], qs[n//3:2*n//3], qs[2*n//3:]]
names=["worst third (most negative)","middle third","best third (closest to passing)"]
out["by_margin_tertile"]=[]
for nm,grp in zip(names,ter):
    kk=[k for k in K if k['parent'] in set(grp)]
    both=sum(k['b'] for k in kk)
    pw2=sum(1 for p in grp if any(k['b'] for k in kk if k['parent']==p))
    lo,hi=P[grp[0]]["worst"],P[grp[-1]]["worst"]
    print(f"  {nm:34s} margin [{lo:7.3f},{hi:7.3f}]  parents {len(grp):3d}  kids {len(kk):4d}  "
          f"both {both:4d} = {100*both/len(kk):5.1f}%   parents w/ >=1 {pw2:3d} = {100*pw2/len(grp):5.1f}%")
    out["by_margin_tertile"].append(dict(tertile=nm, margin_lo=lo, margin_hi=hi,
        parents=len(grp), kids=len(kk), both=both, kid_both_pct=round(100*both/len(kk),2),
        parents_with_pass=pw2, parent_pct=round(100*pw2/len(grp),2)))
json.dump(out, open(f"{ROOT}/work/j46/job4_summary.json","w"), indent=1)
print("\nwrote work/j46/job4_summary.json")
