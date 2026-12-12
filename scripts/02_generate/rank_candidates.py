#!/usr/bin/env python
"""Rank the both-pass children on the spread-normalised worst-leg margin -- the same
criterion used for the Job 6 representatives, with the same IQR scale factors from
work/job6/leg_iqr.json (the IQR of each leg across the 1,981 both-pass designs).
Job 3 showed this is what predicts surviving a re-score: within the passing population
BOTH scorers are noisiest near their own thresholds."""
import csv, json
ROOT="/path/to/PROJECT5"
IQR=json.load(open(f"{ROOT}/work/job6/leg_iqr.json"))
PARBASE={"pdl1_96_120_spread_8_job1":  dict(occl=0.671, epi=21, bsa=2504.6, buns=12, q=-7),
         "pdl1_71_95_spread_124_job0": dict(occl=0.633, epi=19, bsa=2277.7, buns=2,  q=-5)}
def margins(r):
    g=lambda k: float(r[k])
    return {"af3_min_ipae": (1.5-g("af3_min_ipae"))/IQR["af3_min_ipae"],
            "af3_ptm":      (g("af3_ptm")-80.0)/IQR["af3_ptm"],
            "af3_rmsd":     (2.5-g("af3_rmsd"))/IQR["af3_rmsd"],
            "af2_plddt":    (g("af2_binder_plddt")-80.0)/IQR["af2_plddt"],
            "af2_pae":      (10.0-g("af2_pae_interaction"))/IQR["af2_pae"],
            "af2_rmsd":     (1.0-g("af2_binder_rmsd"))/IQR["af2_rmsd"]}
R=[r for r in csv.DictReader(open(f"{ROOT}/work/job7/children_scored.csv")) if r["both_pass"]=="1"]
out=[]
for r in R:
    m=margins(r); worst=min(m,key=m.get)
    P=PARBASE[r["parent"]]
    o=float(r["occl_frac"]); e=int(float(r["n_epitope_blocked"]))
    bsa=float(r["phy_bsa_total"]); bu=float(r["phy_n_buried_unsat_polar"]); q=float(r["phy_net_charge_pH7"])
    # KEY ON (source, child_id).  18 child ids are shared between pd07_s124 and
    # pd03_s124, so a dict keyed on child_id alone silently collapses them -- it did,
    # and three f=0.7 rows displayed the f=0.3 record's numbers.
    out.append(dict(uid=f'{r["source"]}|{r["child_id"]}',
                    child=r["child_id"], parent=r["parent"], source=r["source"], f=r["f"],
                    worst_margin=m[worst], worst_leg=worst, margins=m,
                    occl=o, epi=e, bsa=bsa, buns=bu, buns_binder=float(r["phy_n_buried_unsat_polar_binder"]),
                    hb=float(r["phy_n_hbonds_interface"]), sb=float(r["phy_n_saltbridges_interface"]), q=q,
                    epi_kept=e>=P["epi"],
                    n_wins=sum([o>P["occl"], bu<P["buns"], bsa>P["bsa"], abs(q)<abs(P["q"])]),
                    binder_seq=r.get("binder_seq","")))
json.dump(out, open(f"{ROOT}/work/job7/ranked_candidates.json","w"), indent=1)
for pid in PARBASE:
    g=sorted([x for x in out if x["parent"]==pid], key=lambda x:-x["worst_margin"])
    print("="*104); print(pid)
    print(f"  {'child':>8} {'f':>4} {'margin':>7} {'worst leg':>13} {'occl':>6} {'epi':>5} {'BSA':>7} {'buns':>5} {'q':>4} {'wins':>4} {'epi':>4}")
    for x in g:
        rep=x["child"].split("_generated_")[1].replace("_job0","")
        print(f"  {rep:>8} {x['f']:>4} {x['worst_margin']:7.2f} {x['worst_leg']:>13} {x['occl']:6.3f} "
              f"{x['epi']:3d}/21 {x['bsa']:7.1f} {x['buns']:3.0f}/{x['buns_binder']:.0f} {x['q']:4.0f} "
              f"{x['n_wins']:4d} {'KEPT' if x['epi_kept'] else 'lost':>4}")
    print()
