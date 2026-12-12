#!/usr/bin/env python
"""Does refinement PRESERVE what the parent was selected for?  Paired parent -> child on
epitope coverage, PD-1 occlusion and the interface panel, for Job 6 (f=0.3, passing parents)
and Job 4 (f=0.7, failing parents).  Parent values come from the Phase 10/11 tables, which
were measured with the same two workers on the same kind of coordinates (AF3 refold)."""
import csv, json, statistics as st, collections
ROOT="/path/to/PROJECT5"
BLK={r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/blocking/blocking_sets.csv"))
     if r["set"] in ("A","B","C","D")}
EPI={r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/export/epitope_counts.csv"))}
SETS={}
for r in csv.DictReader(open(f"{ROOT}/work/physics/sets_physics.csv")):
    SETS.setdefault((r["design_id"], r["measure_source"]), r)
def parent_ref(d):
    """AF3-refold-measured row for a campaign design: set A, B or D (never C = AF2 coords)."""
    for s in ("A","B","D"):
        for (did,src),r in SETS.items():
            pass
    return None
# simpler: index sets_physics by design+set
BY={}
for r in csv.DictReader(open(f"{ROOT}/work/physics/sets_physics.csv")):
    BY.setdefault(r["design_id"],{})[r["set"]]=r
def par(d):
    for s in ("A","B","D"):            # all AF3-refold-measured (Phase 10 coordinate rule)
        if s in BY.get(d,{}): return BY[d][s]
    return None
PB={}
for r in csv.DictReader(open(f"{ROOT}/work/blocking/blocking_sets.csv")):
    PB.setdefault(r["design_id"],{})[r["set"]]=r
def parb(d):
    for s in ("A","B","D"):
        if s in PB.get(d,{}): return PB[d][s]
    return None
F=lambda v: None if v in ("","None",None) else float(v)
COLS=[("count_of_22","count_of_22",+1),("occl_frac","occl_frac",+1),
      ("n_epitope_blocked","n_epitope_blocked",+1),("bsa_total","bsa_total",+1),
      ("n_hbonds_interface","n_hbonds_interface",+1),
      ("n_buried_unsat_polar","n_buried_unsat_polar",-1),
      ("n_saltbridges_interface","n_saltbridges_interface",+1)]
out={}
for which, kidcsv, scored in (("job6","job6_epiblock.csv","job6_children.csv"),
                              ("job4","job4_epiblock.csv","job4_children.csv")):
    K={r["child_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/j46/{kidcsv}"))}
    S=list(csv.DictReader(open(f"{ROOT}/work/j46/{scored}")))
    # child epitope count out of 22: n_epitope_blocked is of 21; count_of_22 needs the worker
    print(f"\n{'='*96}\n{which}: {len(K)} children")
    print(f"{'column':26s} {'n':>5} {'par med':>9} {'kid med':>9} {'med delta':>10} "
          f"{'%better':>8} {'%same':>7} {'%worse':>7}")
    res={}
    for name, col, sign in COLS:
        ds=[]; pv=[]; kv=[]
        for s in S:
            p=par(s["parent"]); pb=parb(s["parent"]); k=K.get(s["child_id"])
            if p is None or k is None: continue
            pval = F(p.get(col)) if col in p else None
            if pval is None and pb is not None: pval=F(pb.get(col))
            kval=F(k.get(col))
            if pval is None or kval is None: continue
            ds.append(sign*(kval-pval)); pv.append(pval); kv.append(kval)
        if not ds: print(f"{name:26s}  -- unavailable --"); continue
        better=100*sum(1 for x in ds if x>0)/len(ds)
        same  =100*sum(1 for x in ds if x==0)/len(ds)
        worse =100*sum(1 for x in ds if x<0)/len(ds)
        print(f"{name:26s} {len(ds):5d} {st.median(pv):9.3f} {st.median(kv):9.3f} "
              f"{st.median(ds):+10.3f} {better:7.1f}% {same:6.1f}% {worse:6.1f}%")
        res[name]=dict(n=len(ds), parent_median=round(st.median(pv),4),
            child_median=round(st.median(kv),4), median_delta=round(st.median(ds),4),
            mean_delta=round(sum(ds)/len(ds),4), pct_better=round(better,2),
            pct_same=round(same,2), pct_worse=round(worse,2))
    out[which]=res
json.dump(out, open(f"{ROOT}/work/j46/preserve.json","w"), indent=1)
print("\nwrote work/j46/preserve.json")
