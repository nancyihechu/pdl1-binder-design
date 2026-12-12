#!/usr/bin/env python
"""Epitope coverage (count_of_22) and PD-1 occlusion for Job 4 / Job 6 children,
on each child's own AF3 refolded complex, with the project's own workers unchanged:
  work/blocking/blocking_worker.py  (superposition RMSD, clashes, occlusion, epitope blocked)
  work/physics/physics_worker2.py   (the 17-column interface panel) -- only the columns used.
    usage: epi_block.py <job4|job6> <out.csv>"""
import sys, os, csv, glob
sys.path[:0]=[f"/path/to/PROJECT5/work/{d}" for d in ("blocking","physics","8d")]
from multiprocessing import Pool
import blocking_worker
import physics_worker2 as w2
ROOT="/path/to/PROJECT5"
RUN={"job4":f"{ROOT}/runs/job4/pd07","job6":f"{ROOT}/runs/job6/pd03"}
def one(a):
    cid, ref = a
    r={"child_id":cid}
    b=blocking_worker.one((cid,"child",ref))
    for k in ("sup_rmsd","n_clash_2p5","n_contact_4p0","occl_frac","occl_frac_raw",
              "n_epitope_blocked","epitope_denom"): r[k]=b.get(k)
    r["blocking_err"]=b.get("err","")
    p=w2.one((cid,ref))
    for k in ("bsa_total","bsa_binder","n_hbonds_interface","n_saltbridges_interface",
              "n_buried_unsat_polar","n_buried_unsat_polar_binder","net_charge_pH7",
              "free_cysteines"): r[k]=p.get(k)
    r["phy_err"]=p.get("err","")
    return r
def main():
    w,out=sys.argv[1],sys.argv[2]
    rows=list(csv.DictReader(open(f"{RUN[w]}/inference_metrics/per_example_metrics.csv")))
    T=[]
    for x in rows:
        cid=x["example_id"]; ref=f"{RUN[w]}/inference_samples/{cid}/{cid}_af3_ppi_refolded.cif"
        if os.path.exists(ref): T.append((cid,ref))
    print(f"{w}: {len(T)} refolds")
    with Pool(8) as pl: res=pl.map(one,T,chunksize=8)
    cols=["child_id","sup_rmsd","n_clash_2p5","n_contact_4p0","occl_frac","occl_frac_raw",
          "n_epitope_blocked","epitope_denom","bsa_total","bsa_binder","n_hbonds_interface",
          "n_saltbridges_interface","n_buried_unsat_polar","n_buried_unsat_polar_binder",
          "net_charge_pH7","free_cysteines","blocking_err","phy_err"]
    with open(out,"w",newline="") as fh:
        wr=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); wr.writeheader()
        for r in res: wr.writerow(r)
    print("blocking errors",sum(1 for r in res if r['blocking_err']),
          " physics errors",sum(1 for r in res if r['phy_err']), "->",out)
if __name__=="__main__": main()
