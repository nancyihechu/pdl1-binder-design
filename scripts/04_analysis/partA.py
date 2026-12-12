#!/usr/bin/env python
"""PART A: epitope coverage out of all 22, hotspots INCLUDED, then the per-group bar."""
import csv, json, numpy as np
ROOT="/path/to/PROJECT5"
rows=list(csv.DictReader(open(f"{ROOT}/work/physics/master_bothpass.csv")))
for r in rows: r["count_of_22"]=int(r["count_of_22"]); r["fold_id"]=int(r["fold_id"])
c=np.array([r["count_of_22"] for r in rows])
print(f"n = {len(rows)}   distinct folds = {len({r['fold_id'] for r in rows})}")
print("\n=== DISTRIBUTION over all 1,981 (count of the 22, hotspots included) ===")
q=np.percentile(c,[25,50,75])
print(f"min {c.min()}  Q1 {q[0]:.1f}  median {q[1]:.1f}  Q3 {q[2]:.1f}  max {c.max()}  mean {c.mean():.2f}  sd {c.std(ddof=1):.2f}")
print("\nfull histogram:")
for v in range(c.min(),c.max()+1):
    n=(c==v).sum()
    print(f"  {v:2d}: {n:5d}  {'#'*int(n/8)}")

GUID=["nohot","focused","spread"]
print("\n=== HOW MANY REACH EACH VALUE (>= v), with distinct folds ===")
print(f"{'v':>3} {'designs':>8} {'%':>6} {'folds':>6} | " + " | ".join(f"{g:>18}" for g in GUID))
print(f"{'':>3} {'':>8} {'':>6} {'':>6} | " + " | ".join(f"{'designs/folds':>18}" for g in GUID))
tab={}
for v in range(15,23):
    sel=[r for r in rows if r["count_of_22"]>=v]
    f=len({r["fold_id"] for r in sel})
    per={}
    for g in GUID:
        s=[r for r in sel if r["guidance"]==g]
        per[g]=(len(s), len({r["fold_id"] for r in s}))
    tab[v]={"designs":len(sel),"folds":f,"per_guidance":per}
    print(f"{v:>3} {len(sel):>8} {100*len(sel)/len(rows):>5.1f}% {f:>6} | "
          + " | ".join(f"{per[g][0]:>9d} /{per[g][1]:>7d}" for g in GUID))

print("\n=== DISTRIBUTION BY GUIDANCE (all 1,981) ===")
print(f"{'guidance':>9} {'n':>5} {'folds':>6} {'min':>4} {'Q1':>5} {'med':>5} {'Q3':>5} {'max':>4} {'mean':>6}")
bygu={}
for g in GUID:
    s=np.array([r["count_of_22"] for r in rows if r["guidance"]==g])
    fg=len({r["fold_id"] for r in rows if r["guidance"]==g})
    qq=np.percentile(s,[25,50,75])
    bygu[g]={"n":int(s.size),"folds":fg,"min":int(s.min()),"q1":float(qq[0]),"median":float(qq[1]),
             "q3":float(qq[2]),"max":int(s.max()),"mean":float(s.mean())}
    print(f"{g:>9} {s.size:>5} {fg:>6} {s.min():>4} {qq[0]:>5.1f} {qq[1]:>5.1f} {qq[2]:>5.1f} {s.max():>4} {s.mean():>6.2f}")

# ---- the per-group bar ----
BAR={"nohot":19,"focused":20,"spread":21}
HOTS={"nohot":0,"focused":3,"spread":7}
print("\n=== THE PER-GROUP BAR ===")
print(f"{'guidance':>9} {'bar':>4} {'hotspots given':>15} {'unaided req.':>13} {'designs':>8} {'of':>6} {'%':>6} {'folds':>6} {'of':>5}")
surv=[]; summary={}
for g in GUID:
    s=[r for r in rows if r["guidance"]==g]
    k=[r for r in s if r["count_of_22"]>=BAR[g]]
    surv+=k
    summary[g]={"bar":BAR[g],"hotspots_given":HOTS[g],"unaided_required":BAR[g]-HOTS[g],
                "n_in_group":len(s),"n_survive":len(k),
                "folds_in_group":len({r['fold_id'] for r in s}),
                "folds_survive":len({r['fold_id'] for r in k})}
    print(f"{g:>9} {BAR[g]:>4} {HOTS[g]:>15} {BAR[g]-HOTS[g]:>13} {len(k):>8} {len(s):>6} "
          f"{100*len(k)/len(s):>5.1f}% {len({r['fold_id'] for r in k}):>6} {len({r['fold_id'] for r in s}):>5}")
tf=len({r["fold_id"] for r in surv})
print(f"{'TOTAL':>9} {'':>4} {'':>15} {'':>13} {len(surv):>8} {len(rows):>6} {100*len(surv)/len(rows):>5.1f}% {tf:>6} {193:>5}")
zero=[g for g in GUID if summary[g]["n_survive"]==0]
print("\ngroups with ZERO survivors:", zero if zero else "none")
for r in surv: r["_bar_pass"]=1
json.dump({"n":len(rows),"dist":{int(v):int((c==v).sum()) for v in range(c.min(),c.max()+1)},
           "quartiles":{"min":int(c.min()),"q1":float(q[0]),"median":float(q[1]),"q3":float(q[2]),
                        "max":int(c.max()),"mean":float(c.mean())},
           "cumulative":tab,"by_guidance":bygu,"bar":summary,
           "total_survivors":len(surv),"total_folds_survive":tf},
          open(f"{ROOT}/work/physics/partA_summary.json","w"),indent=1)
with open(f"{ROOT}/work/physics/partA_survivors.json","w") as fh:
    json.dump(sorted(r["design_id"] for r in surv),fh)
print("\nwrote partA_summary.json and partA_survivors.json")
