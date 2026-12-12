#!/usr/bin/env python
"""Sanity-check a generated binder complex.

Reports chain composition, binder length and sequence, whether the target was
preserved, and how close the binder lands to the three conditioned hotspots.

Usage: python check_design.py <generated.cif> [...]
"""
import sys

import numpy as np
from biotite.sequence import ProteinSequence
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure

# Target is 115 residues; in output numbering it restarts at 1, so the
# conditioned hotspots auth 56/115/123 appear at 39/98/106.
HOTSPOTS = {39: "TYR", 98: "MET", 106: "TYR"}
TARGET_LEN = 115

for path in sys.argv[1:]:
    print("=" * 76)
    print(path)
    arr = get_structure(CIFFile.read(path), model=1, use_author_fields=True)
    arr = arr[filter_amino_acids(arr) & (arr.element != "H")]

    chains = sorted(set(arr.chain_id))
    info = {}
    for ch in chains:
        m = arr.chain_id == ch
        ids, names = get_residues(arr[m])
        seq = "".join(ProteinSequence.convert_letter_3to1(str(n)) for n in names)
        info[ch] = (len(ids), int(ids.min()), int(ids.max()), seq, m)
        print(f"  chain {ch}: {len(ids):3} residues (res_id {ids.min()}-{ids.max()}), {m.sum()} heavy atoms")

    # The target is the 115-residue chain; the binder is the other one.
    tgt_ch = [c for c in chains if info[c][0] == TARGET_LEN]
    bnd_ch = [c for c in chains if info[c][0] != TARGET_LEN]
    if not tgt_ch or not bnd_ch:
        print("  !! could not identify target/binder by length")
        continue
    tgt_ch, bnd_ch = tgt_ch[0], bnd_ch[0]

    n_b, lo, hi, seq_b, mb = info[bnd_ch]
    n_t, _, _, seq_t, mt = info[tgt_ch]
    print(f"\n  BINDER = chain {bnd_ch}: {n_b} residues  (requested 75-85)  "
          f"{'OK' if 75 <= n_b <= 85 else '** OUT OF RANGE **'}")
    print(f"    sequence: {seq_b}")
    print(f"  TARGET = chain {tgt_ch}: {n_t} residues")
    print(f"    sequence: {seq_t}")

    # Confirm the target sequence came through unchanged and hotspot identities held.
    print("\n  hotspot identity check (output res_id -> expected):")
    tgt = arr[mt]
    for rid, exp in HOTSPOTS.items():
        m = tgt.res_id == rid
        got = str(tgt.res_name[m][0]) if m.sum() else "ABSENT"
        print(f"    {rid:>4}: {got:<5} expected {exp:<5} {'OK' if got == exp else '** MISMATCH **'}")

    # Distance from binder to each hotspot sidechain.
    bnd = arr[mb]
    print("\n  binder proximity to conditioned hotspots (min heavy-atom distance):")
    for rid, exp in HOTSPOTS.items():
        m = tgt.res_id == rid
        if not m.sum():
            continue
        d = np.linalg.norm(tgt.coord[m][:, None, :] - bnd.coord[None, :, :], axis=-1)
        print(f"    {exp}{rid:<4} -> {d.min():5.2f} A")

    # Overall interface size, same 5 A criterion as the PD-1 analysis.
    d_all = np.linalg.norm(tgt.coord[:, None, :] - bnd.coord[None, :, :], axis=-1)
    contact_res = sorted({int(r) for r in tgt.res_id[(d_all <= 5.0).any(axis=1)]})
    print(f"\n  target residues within 5 A of binder: {len(contact_res)}")
    print(f"    {contact_res}")
    hit = [r for r in HOTSPOTS if r in contact_res]
    print(f"    of the 3 conditioned hotspots, engaged: {len(hit)}/3 -> {hit}")
