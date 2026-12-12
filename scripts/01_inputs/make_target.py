#!/usr/bin/env python
"""Build the PD-L1-only target from 4ZQK: keep author chain A, drop chain B (PD-1)
and the sodium ion. Report gaps and missing atoms rather than repairing anything.

Usage: python make_target.py <in.cif> <out.cif>
"""
import sys

import numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure, set_structure

src, dst = sys.argv[1], sys.argv[2]

cif = CIFFile.read(src)
auth = get_structure(cif, model=1, use_author_fields=True)
label = get_structure(cif, model=1, use_author_fields=False)

print(f"input  : {src}")
print(f"  model 1 atoms          : {auth.array_length()}")
print(f"  author chains          : {sorted(set(auth.chain_id))}")
print(f"  non-amino-acid comps   : {sorted(set(auth.res_name[~filter_amino_acids(auth)]))}")
print(f"  hydrogens present      : {(auth.element == 'H').sum()}")

keep = (auth.chain_id == "A") & filter_amino_acids(auth)
tgt = auth[keep]
tgt_label = label[keep]

ids, names = get_residues(tgt)
print(f"\nkept   : author chain A, amino acids only")
print(f"  atoms                  : {tgt.array_length()}")
print(f"  residues               : {len(ids)}")
print(f"  auth_seq_id range      : {ids.min()}-{ids.max()}")
print(f"  label_seq_id range     : {tgt_label.res_id.min()}-{tgt_label.res_id.max()}")
print(f"  auth - label offset    : {sorted(set(tgt.res_id - tgt_label.res_id))}")
print(f"  altloc values          : {sorted(set(tgt.label_alt_id)) if hasattr(tgt, 'label_alt_id') else 'n/a'}")

# Numbering gaps in the author sequence (unmodelled residues).
gaps = [
    (int(a), int(b))
    for a, b in zip(ids[:-1], ids[1:])
    if b != a + 1
]
print(f"  author numbering gaps  : {gaps if gaps else 'none (contiguous)'}")

# Residues missing heavy atoms, by comparing against the per-residue atom count
# expected for that amino acid. Report only; do not repair.
EXPECTED = {
    "ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9,
    "GLY": 4, "HIS": 10, "ILE": 8, "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11,
    "PRO": 7, "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7,
}
incomplete = []
for rid, rnm in zip(ids, names):
    m = tgt.res_id == rid
    n = int((tgt.element[m] != "H").sum())
    exp = EXPECTED.get(str(rnm))
    if exp is not None and n < exp:
        missing = exp - n
        incomplete.append((int(rid), str(rnm), n, exp, missing))
if incomplete:
    print(f"  residues missing heavy atoms ({len(incomplete)}):")
    for rid, rnm, n, exp, missing in incomplete:
        print(f"    {rnm}{rid}: {n}/{exp} heavy atoms ({missing} missing)")
else:
    print("  residues missing heavy atoms: none")

out = CIFFile()
set_structure(out, tgt)
out.write(dst)
print(f"\nwrote  : {dst}")

# Read the written file straight back and confirm the numbering we will key the
# condition spec against.
back = CIFFile.read(dst)
b_auth = get_structure(back, model=1, use_author_fields=True)
b_label = get_structure(back, model=1, use_author_fields=False)
print("verify written file:")
print(f"  chains (label/auth)    : {sorted(set(b_label.chain_id))} / {sorted(set(b_auth.chain_id))}")
print(f"  atoms                  : {b_auth.array_length()}")
print(f"  label_seq_id range     : {b_label.res_id.min()}-{b_label.res_id.max()}")
print(f"  auth_seq_id range      : {b_auth.res_id.min()}-{b_auth.res_id.max()}")

# Spot-check the three hotspot residues in both schemes.
print("  hotspot spot-check (auth -> label -> res_name):")
for a in (56, 115, 123):
    m = b_auth.res_id == a
    if m.sum():
        print(f"    auth {a:3} -> label {int(b_label.res_id[m][0]):3} -> {b_auth.res_name[m][0]}")
    else:
        print(f"    auth {a:3} -> ABSENT")
for l in (39, 98, 106):
    m = b_label.res_id == l
    if m.sum():
        atoms = sorted(set(b_label.atom_name[m]))
        print(f"    label {l:3} -> auth {int(b_auth.res_id[m][0]):3} -> {b_label.res_name[m][0]}  atoms={atoms}")
