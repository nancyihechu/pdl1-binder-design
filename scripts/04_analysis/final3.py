#!/usr/bin/env python
"""Shortlist the 93 survivors for a defensible final 3.
Robustness = the project's existing spread-normalised worst-leg margin (work/job6/leg_iqr.json,
each leg's distance to its own threshold divided by that leg's IQR over the 1,981 both-pass
designs), which Job 3 showed is what predicts surviving a re-score."""
import csv, json
import numpy as np
ROOT="/path/to/PROJECT5"
IQR=json.load(open(f"{ROOT}/work/job6/leg_iqr.json"))
rows=[r for r in csv.DictReader(open(f"{ROOT}/work/physics/bothpass_physics.csv"))]
for r in rows:
    f=lambda k: float(r[k])
    legs={"af3_min_ipae":(1.5-f("af3_min_ipae_coi"))/IQR["af3_min_ipae"],
          "af3_ptm":(f("af3_ptm_coi")-80)/IQR["af3_ptm"],
          "af3_rmsd":(2.5-f("af3_binder_only_rmsd"))/IQR["af3_rmsd"],
          "af2_plddt":(f("af2_binder_plddt")-80)/IQR["af2_plddt"],
          "af2_pae":(10-f("af2_pae_interaction"))/IQR["af2_pae"],
          "af2_rmsd":(1.0-f("af2_binder_rmsd"))/IQR["af2_rmsd"]}
    r["worst_leg"]=min(legs,key=legs.get); r["worst_margin"]=min(legs.values())
S=[r for r in rows if r["passed_group_bar"]=="1"]
print(f"survivors {len(S)}  folds {len({r['fold_id'] for r in S})}")
print("\n=== survivors ranked by robustness (worst-leg margin in IQRs) ===")
S.sort(key=lambda r:-r["worst_margin"])
hdr=('%-30s %-7s %4s %3s %3s %6s %3s %3s %5s %6s %-11s'%
     ('design_id','guid','fold','L','c22','BSAtot','HB','un','netq','margin','worst leg'))
print(hdr); print('-'*len(hdr))
for r in S[:20]:
    print('%-30s %-7s %4s %3s %3s %6.0f %3s %3s %5s %6.2f %-11s'%(
        r['design_id'],r['guidance'],r['fold_id'],r['binder_length'],r['count_of_22'],
        float(r['bsa_total']),r['n_hbonds_interface'],r['n_buried_unsat_polar'],
        r['net_charge_pH7'],r['worst_margin'],r['worst_leg']))
print("\nworst-leg distribution over the 93:",
      {k:sum(1 for r in S if r['worst_leg']==k) for k in sorted({r['worst_leg'] for r in S})})
print("margin: min %.2f  median %.2f  max %.2f"%(min(r['worst_margin'] for r in S),
      float(np.median([r['worst_margin'] for r in S])),max(r['worst_margin'] for r in S)))
print("\n=== all 4 non-spread survivors, full numbers ===")
for r in S:
    if r['guidance']!='spread':
        print(f"  {r['design_id']}  {r['guidance']} fold {r['fold_id']} L={r['binder_length']} "
              f"c22={r['count_of_22']} BSA={float(r['bsa_total']):.0f} HB={r['n_hbonds_interface']} "
              f"SB={r['n_saltbridges_interface']} unsat={r['n_buried_unsat_polar']} "
              f"q={r['net_charge_pH7']} hyd={r['binder_buried_hydrophobic_frac']} "
              f"margin={r['worst_margin']:.2f} ({r['worst_leg']}) freeCys={r['free_cysteines']}")
print("\n=== low-unsatisfied-polar survivors (<=3) with BSA >= 2000 ===")
cand=[r for r in S if int(r['n_buried_unsat_polar'])<=3 and float(r['bsa_total'])>=2000]
cand.sort(key=lambda r:-float(r['bsa_total']))
for r in cand:
    print(f"  {r['design_id']} fold {r['fold_id']} L={r['binder_length']} c22={r['count_of_22']} "
          f"BSA={float(r['bsa_total']):.0f} HB={r['n_hbonds_interface']} unsat={r['n_buried_unsat_polar']} "
          f"q={r['net_charge_pH7']} margin={r['worst_margin']:.2f} ({r['worst_leg']}) "
          f"freeCys={r['free_cysteines']} run={r['longest_same_residue_run']}")
# fold 80 = the only nohot fold among survivors
print("\n=== fold 80 members among the 93 (the only fold holding nohot survivors) ===")
for r in S:
    if r['fold_id']=='80':
        print(f"  {r['design_id']} {r['guidance']} c22={r['count_of_22']} BSA={float(r['bsa_total']):.0f} "
              f"HB={r['n_hbonds_interface']} unsat={r['n_buried_unsat_polar']} margin={r['worst_margin']:.2f}")
out=f"{ROOT}/work/physics/survivors_ranked.csv"
cols=list(rows[0].keys())
with open(out,"w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols); w.writeheader(); w.writerows(S)
print("\nwrote",out)
