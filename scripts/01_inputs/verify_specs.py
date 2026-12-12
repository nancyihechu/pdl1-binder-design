#!/usr/bin/env python
"""Verify every campaign cell's materialized annotated CIF.

Checks, per cell: hotspot atom count + residue identities + atom names, sequence
conditioning coverage, coordinate-group membership, and expandable-segment length bounds.
All read back out of the CIF the repo's own writer produced.

Usage: python verify_specs.py <cif_dir>
"""
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from biotite.structure.io.pdbx import CIFFile

EXPECT_BOUNDS = {"50_70": (50, 70), "71_95": (71, 95), "96_120": (96, 120)}
EXPECT_HOT = {"nohot": {}, 
              "focused": {56: ("TYR", {"CG","OH"}), 115: ("MET", {"CG","SD"}), 123: ("TYR", {"CD2","OH"})},
              "spread":  {20: ("THR", {"OG1","CG2"}), 26: ("ASP", {"CG","OD1"}),
                          54: ("ILE", {"CG1","CD1"}), 76: ("VAL", {"CG1","CG2"}),
                          113:("ARG", {"CG","CZ"}),  115:("MET", {"CG","SD"}),
                          124:("LYS", {"CG","NZ"})}}
TARGET_LEN = 115
OFFSET = 17   # output res_id = auth - 17

ok_all = True
print(f"{'cell':<22}{'atoms':>7}{'hot_atoms':>10}{'hot_res':>8}{'tgt_seq':>8}{'bnd_msk':>8}"
      f"{'grp1_atoms':>11}{'len_min':>8}{'len_max':>8}  status")
for p in sorted(Path(sys.argv[1]).glob("*.cif")):
    cell = p.stem
    bin_key = "_".join(cell.split("_")[1:-1])
    guide = cell.split("_")[-1]
    site = CIFFile.read(p).block["atom_site"]
    g = lambda k: site[k].as_array(str) if k in site.keys() else None
    comp, lseq, atom = g("label_comp_id"), g("label_seq_id"), g("label_atom_id")
    hot, seq, grp = g("condition_hotspot_1_atom"), g("condition_sequence_1_residue"), g("condition_CoordinateGroup_1_atom")
    smin, smax = g("annotation_expsegmin_1_residue"), g("annotation_expsegmax_1_residue")
    n = len(comp)

    hot_idx = [i for i in range(n) if hot is not None and hot[i] == "True"]
    hot_res = defaultdict(set)
    hot_name = {}
    for i in hot_idx:
        rid = int(lseq[i]) + OFFSET          # back to auth/literature numbering
        hot_res[rid].add(atom[i]); hot_name[rid] = comp[i]
    # Residue-level sequence conditioning, per chain: the target's 115 residues must all
    # carry their real res_name; the binder's expandable segment must be masked "<M>".
    asym = g("label_asym_id")
    seq_by_chain = defaultdict(set)
    for i in range(n):
        seq_by_chain[asym[i]].add((lseq[i], seq[i], comp[i]))
    tgt_real = {c: sum(1 for (_, v, cp) in rs if v == cp) for c, rs in seq_by_chain.items()}
    tgt_mask = {c: sum(1 for (_, v, _) in rs if v == "<M>") for c, rs in seq_by_chain.items()}
    n_seq = max(tgt_real.values())
    n_mask = max(tgt_mask.values())
    n_grp1 = int(np.sum(grp == "1"))
    bounds = sorted({(int(smin[i]), int(smax[i])) for i in range(n) if smin[i] != "-1"})

    errs = []
    exp = EXPECT_HOT[guide]
    if set(hot_res) != set(exp):
        errs.append(f"hotspot residues {sorted(hot_res)} != {sorted(exp)}")
    for rid, (aa, atoms) in exp.items():
        if rid not in hot_res: continue
        if hot_name[rid] != aa: errs.append(f"res {rid} is {hot_name[rid]} not {aa}")
        if hot_res[rid] != atoms: errs.append(f"res {rid} atoms {sorted(hot_res[rid])} != {sorted(atoms)}")
    if len(hot_idx) != 2 * len(exp):
        errs.append(f"{len(hot_idx)} hotspot atoms, expected {2*len(exp)}")
    if n_seq != TARGET_LEN:
        errs.append(f"sequence-conditioned target residues {n_seq} != {TARGET_LEN}")
    if n_mask != 1:
        errs.append(f"masked binder segments {n_mask} != 1")
    if n_grp1 != TARGET_LEN * 4:
        errs.append(f"group-1 atoms {n_grp1} != {TARGET_LEN*4}")
    if bounds != [EXPECT_BOUNDS[bin_key]]:
        errs.append(f"length bounds {bounds} != [{EXPECT_BOUNDS[bin_key]}]")

    lo, hi = (bounds[0] if bounds else (0, 0))
    status = "OK" if not errs else "** " + "; ".join(errs)
    if errs: ok_all = False
    print(f"{cell:<22}{n:>7}{len(hot_idx):>10}{len(hot_res):>8}{n_seq:>8}{n_mask:>8}"
          f"{n_grp1:>11}{lo:>8}{hi:>8}  {status}")

print("\nALL NINE CELLS OK" if ok_all else "\n** PROBLEMS ABOVE **")
