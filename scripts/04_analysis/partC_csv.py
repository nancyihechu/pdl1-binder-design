#!/usr/bin/env python
"""PART C: one CSV, one row per design, all 1,981 both-pass designs (physics ran on every
one of them, so the 200 controls are a labelled subset rather than extra rows), sorted by
buried area descending."""
import csv, json
ROOT="/path/to/PROJECT5"
m={r["design_id"]:r for r in csv.DictReader(open(f"{ROOT}/work/physics/master_bothpass.csv"))}
ph={r["design_id"]:r for r in csv.DictReader(open(f"{ROOT}/work/physics/physics_all1981.csv"))}
surv=set(json.load(open(f"{ROOT}/work/physics/partA_survivors.json")))
ctl=set(json.load(open(f"{ROOT}/work/physics/partB_controls.json"))["ids"])
BAR={"nohot":19,"focused":20,"spread":21}
cols=["design_id","cell","guidance","length_bin","binder_length","fold_id","count_of_22",
      "group_bar","passed_group_bar","in_control_200",
      "bsa_total","bsa_binder","n_hbonds_interface","n_saltbridges_interface",
      "binder_buried_hydrophobic_frac","n_buried_unsat_polar","n_buried_unsat_polar_binder",
      "net_charge_pH7","exposed_hydrophobic_frac","exposed_hydrophobic_frac_sc",
      "free_cysteines","longest_same_residue_run",
      "af3_min_ipae_coi","af3_ptm_coi","af3_binder_only_rmsd",
      "af2_binder_plddt","af2_pae_interaction","af2_binder_rmsd","binder_seq"]
rows=[]
for d,r in m.items():
    p=ph[d]
    assert int(p["binder_len_struct"])==int(r["binder_length"]), d
    rows.append({**{k:r[k] for k in ["design_id","cell","guidance","length_bin","binder_length",
                 "fold_id","count_of_22","af3_min_ipae_coi","af3_ptm_coi","af3_binder_only_rmsd",
                 "af2_binder_plddt","af2_pae_interaction","af2_binder_rmsd"]},
                 "group_bar":BAR[r["guidance"]],
                 "passed_group_bar":int(d in surv),"in_control_200":int(d in ctl),
                 **{k:p[k] for k in ["bsa_total","bsa_binder","n_hbonds_interface",
                    "n_saltbridges_interface","binder_buried_hydrophobic_frac",
                    "n_buried_unsat_polar","n_buried_unsat_polar_binder","net_charge_pH7",
                    "exposed_hydrophobic_frac","exposed_hydrophobic_frac_sc","free_cysteines",
                    "longest_same_residue_run","binder_seq"]}})
rows.sort(key=lambda r: -float(r["bsa_total"]))
out=f"{ROOT}/work/physics/bothpass_physics.csv"
with open(out,"w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=cols); w.writeheader(); w.writerows(rows)
print(f"rows {len(rows)}  survivors {sum(int(r['passed_group_bar']) for r in rows)} "
      f"controls {sum(int(r['in_control_200']) for r in rows)}")
print("wrote",out)
