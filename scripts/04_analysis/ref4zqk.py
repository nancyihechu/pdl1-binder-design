#!/usr/bin/env python
"""REFERENCE ROW: the natural complex. 4ZQK chain A (PD-L1) as target, chain B (PD-1) as
binder, through the IDENTICAL physics panel, cutoffs and conventions as every design.

PD-1 binds PD-L1 with Kd = 8.2 uM (Cheng et al., J Biol Chem 2013, 288:11771-11785,
surface plasmon resonance).  The number is recorded for context ONLY; nothing in this
panel predicts an affinity and no design is converted to a Kd.

Two caveats that belong with every use of this row:
 1. It is a CRYSTAL structure, not a prediction, so it is not strictly commensurable with
    the predicted complexes -- a predicted interface is built to look good to the predictor.
 2. 4ZQK chain A is MISSING SIDE-CHAIN HEAVY ATOMS for 13 residues (Phase 3), one of which
    (ARG125) is an interface residue with 7/11 heavy atoms present.  Those atoms cannot
    contribute to BSA, H-bonds or salt bridges here, so the reference is a slight
    UNDER-estimate on every contact-based column.
 3. The epitope count is 22/22 BY CONSTRUCTION -- the 22 residues were *defined* as the
    PD-L1 residues within 5.0 A of PD-1 in this very structure.  It is the definition's
    fixed point, not a measurement, and is reported as such.
"""
import sys, json
import numpy as np
sys.path.insert(0, "/path/to/PROJECT5/work/physics")
import physics_worker2 as w2
from biotite.structure import get_residues

ROOT = "/path/to/PROJECT5"
CIF = f"{ROOT}/downloads/4zqk/4zqk.cif"
EPITOPE_AUTH = [18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]

arr = w2.load(CIF)
chains = sorted(set(arr.chain_id))
seqs, nres = {}, {}
for c in chains:
    ids, nm = get_residues(arr[arr.chain_id == c]); nres[c] = len(ids)
    seqs[c] = "".join(w2.AA3.get(str(x), "X") for x in nm)
print("chains after amino-acid + heavy-atom filter:", {c: nres[c] for c in chains})
print("chain A == the Phase 3 PD-L1 target sequence:", seqs["A"] == w2.TARGET_SEQ)
assert seqs["A"] == w2.TARGET_SEQ, "chain A is not the project's target sequence"
print(f"chain B (PD-1) {nres['B']} residues: {seqs['B']}")

res = w2.one(("REF|4zqk_crystal_PD1", CIF))
assert not res.get("err"), res
print("\ntarget chain picked:", res["target_chain"], " binder chain picked:", res["binder_chain"])
assert res["target_chain"] == "A" and res["binder_chain"] == "B"

# epitope count on AUTHOR numbering (crystal is auth 18-132; designs are renumbered 1-115)
t = arr[arr.chain_id == "A"]; b = arr[arr.chain_id == "B"]
d = np.linalg.norm(t.coord[:, None, :] - b.coord[None, :, :], axis=-1)
contact = {int(r) for r in t.res_id[(d <= 5.0).any(axis=1)]}
hit = sorted(contact & set(EPITOPE_AUTH))
print(f"\nepitope residues contacted (auth numbering, 5.0 A heavy atom): {len(hit)}/22")
print("  ", hit)
assert len(hit) == 22, "the 22-residue epitope must reproduce from its own defining structure"
res["count_of_22"] = len(hit)
res["n_target_contacts_total"] = len(contact)
res["set"] = "REF"; res["measure_source"] = "crystal"
res["design_id"] = "4zqk_crystal_PD1"
res["cell"] = "natural"; res["guidance"] = "natural"
res["binder_length"] = nres["B"]
json.dump(res, open(f"{ROOT}/work/physics/ref4zqk.json", "w"), indent=1, default=str)
print("\n=== 4ZQK NATURAL COMPLEX, physics panel ===")
for k in ["binder_length", "n_atoms", "count_of_22", "n_target_contacts_total",
          "bsa_total", "bsa_binder", "n_hbonds_interface", "n_saltbridges_interface",
          "binder_buried_hydrophobic_frac", "n_buried_unsat_polar",
          "n_buried_unsat_polar_binder", "net_charge_pH7", "exposed_hydrophobic_frac",
          "exposed_hydrophobic_frac_sc", "free_cysteines", "longest_same_residue_run"]:
    print(f"  {k:34} {res[k]}")
print("\nwrote work/physics/ref4zqk.json")
