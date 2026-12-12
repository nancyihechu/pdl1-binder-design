"""work/export/funnel_folds.csv -- the folds-first funnel, folds before designs.

Stages are NOT sequential survivors of one another: af3_pass and af2_pass are two
independent scorers applied to the same 9,900, and both_pass is their intersection.
Folds are counted by the repo's own diversity_foldseek (foldseek easy-cluster
--alignment-type 1 --cov-mode 0 --min-seq-id 0.0 --tmscore-threshold 0.5), clustered
WITHIN each group, so a fold id is only comparable inside its own row.
"""
import json, csv
clu=json.load(open("work/export/_funnel_clusters.json"))
STAGES=["generated","af3_pass","af2_pass","both_pass"]
cells=sorted({k.split("|")[1] for k in clu if k.split("|")[1]!="POOLED"})
rows=[]
for st in STAGES:
    for cl in cells+["POOLED"]:
        k=f"{st}|{cl}"
        if k not in clu: continue
        g=clu[k]; n=g["n"]; f=g["n_clusters"]
        rows.append(dict(stage=st, cell=cl, designs=n, folds=f,
                         designs_per_fold=round(n/f,2) if f else "",
                         folds_per_1100=round(1100*f/1100,2) if cl!="POOLED" else ""))
with open("work/export/funnel_folds.csv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=["stage","cell","designs","folds","designs_per_fold"])
    w.writeheader()
    for r in rows: w.writerow({k:r[k] for k in w.fieldnames})
print("wrote funnel_folds.csv",len(rows),"rows")
print(f"\n{'stage':12s}{'cell':16s}{'folds':>7s}{'designs':>9s}{'d/fold':>8s}")
for r in rows:
    print(f"{r['stage']:12s}{r['cell']:16s}{r['folds']:>7d}{r['designs']:>9d}{r['designs_per_fold']:>8}")
