#!/usr/bin/env python
"""PD-L1 / PD-1 interface analysis for 4ZQK.

Heavy-atom contacts (any heavy atom to any heavy atom) within a distance cutoff.
Reports PD-L1 (chain A) residues contacting PD-1 (chain B), in BOTH numbering
schemes, so the condition-spec res_id can be chosen deliberately.

Usage: python interface.py <path-to-4zqk.cif> [cutoff]
"""
import sys

import numpy as np
from biotite.structure import filter_amino_acids
from biotite.structure.io.pdbx import CIFFile, get_structure

path = sys.argv[1]
cutoff = float(sys.argv[2]) if len(sys.argv) > 2 else 5.0

cif = CIFFile.read(path)

# Author numbering (what the PDB entry and the literature use).
auth = get_structure(cif, model=1, use_author_fields=True)
# Label numbering (mmCIF label_seq_id, 1-based per entity).
label = get_structure(cif, model=1, use_author_fields=False)

print(f"file={path}  cutoff={cutoff} A  heavy atoms only")
print(f"atoms in model 1: {auth.array_length()}")

# Keep protein only, drop hydrogens and the sodium / solvent.
prot = filter_amino_acids(auth) & (auth.element != "H")
auth_p = auth[prot]
label_p = label[prot]  # same atom order -> index-aligned
assert auth_p.array_length() == label_p.array_length()

print("\nchains (author):", sorted(set(auth_p.chain_id)))
for ch in sorted(set(auth_p.chain_id)):
    m = auth_p.chain_id == ch
    print(
        f"  auth chain {ch}: {m.sum()} heavy protein atoms, "
        f"auth_seq {auth_p.res_id[m].min()}-{auth_p.res_id[m].max()}, "
        f"label_asym {sorted(set(label_p.chain_id[m]))}, "
        f"label_seq {label_p.res_id[m].min()}-{label_p.res_id[m].max()}"
    )

target = auth_p.chain_id == "A"  # PD-L1
partner = auth_p.chain_id == "B"  # PD-1
if target.sum() == 0 or partner.sum() == 0:
    sys.exit("expected author chains A (PD-L1) and B (PD-1)")

t_xyz = auth_p.coord[target]
p_xyz = auth_p.coord[partner]

# Full pairwise distances; the interface is small enough that this is cheap.
d = np.linalg.norm(t_xyz[:, None, :] - p_xyz[None, :, :], axis=-1)
close = d <= cutoff

t_res = auth_p.res_id[target]
t_nam = auth_p.res_name[target]
t_atm = auth_p.atom_name[target]
t_lab = label_p.res_id[target]
p_res = auth_p.res_id[partner]
p_nam = auth_p.res_name[partner]

hits = {}
for i in np.where(close.any(axis=1))[0]:
    key = int(t_res[i])
    rec = hits.setdefault(
        key,
        {
            "res_name": str(t_nam[i]),
            "label_seq": int(t_lab[i]),
            "atoms": set(),
            "min_d": 9e9,
            "partners": set(),
        },
    )
    js = np.where(close[i])[0]
    rec["atoms"].add(str(t_atm[i]))
    rec["min_d"] = min(rec["min_d"], float(d[i, js].min()))
    for j in js:
        rec["partners"].add(f"{p_nam[j]}{p_res[j]}")

print(f"\n{'='*78}\nPD-L1 (chain A) residues within {cutoff} A of PD-1 (chain B)\n{'='*78}")
print(f"{'auth':>5} {'label':>5} {'res':>4} {'minD':>6}  {'contact atoms':<34} PD-1 partners")
for k in sorted(hits):
    r = hits[k]
    print(
        f"{k:>5} {r['label_seq']:>5} {r['res_name']:>4} {r['min_d']:>6.2f}  "
        f"{','.join(sorted(r['atoms'])):<34} {' '.join(sorted(r['partners']))}"
    )

print(f"\ntotal PD-L1 interface residues: {len(hits)}")
print("auth_seq_id list :", ", ".join(str(k) for k in sorted(hits)))
print("label_seq_id list:", ", ".join(str(hits[k]["label_seq"]) for k in sorted(hits)))
offset = {k - hits[k]["label_seq"] for k in hits}
print("auth - label offset(s):", offset)

# Sidechain-only view: better hotspot candidates than backbone-only contacts.
bb = {"N", "CA", "C", "O", "OXT"}
print("\nresidues whose SIDE CHAIN reaches the interface (hotspot candidates):")
for k in sorted(hits):
    sc = sorted(a for a in hits[k]["atoms"] if a not in bb)
    if sc:
        print(f"  {hits[k]['res_name']}{k:<4} sidechain atoms in contact: {','.join(sc)}")
