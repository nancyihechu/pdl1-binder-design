#!/usr/bin/env python
"""Pick a SPREAD hotspot set from the Phase 3 PD-1 epitope.

Candidates = the Phase 3 interface residues (5 A heavy-atom cutoff to PD-1) that
make contact through a SIDE-CHAIN atom. Selection = farthest-point sampling on
side-chain centroids, seeded at the residue closest to the epitope centroid, so
the set covers the face instead of clustering.

Reports completeness of each residue's side chain (Phase 3 found 13 PD-L1
residues with missing side-chain heavy atoms) and the contact side-chain atoms.

Usage: python pick_spread_hotspots.py <4zqk.cif> <n_pick>
"""
import sys

import numpy as np
from biotite.structure import filter_amino_acids
from biotite.structure.io.pdbx import CIFFile, get_structure

path, npick = sys.argv[1], int(sys.argv[2])
BB = {"N", "CA", "C", "O", "OXT"}
EXPECTED = {"ALA":5,"ARG":11,"ASN":8,"ASP":8,"CYS":6,"GLN":9,"GLU":9,"GLY":4,
            "HIS":10,"ILE":8,"LEU":8,"LYS":9,"MET":8,"PHE":11,"PRO":7,"SER":6,
            "THR":7,"TRP":14,"TYR":12,"VAL":7}

arr = get_structure(CIFFile.read(path), model=1, use_author_fields=True)
arr = arr[filter_amino_acids(arr) & (arr.element != "H")]
A, B = arr[arr.chain_id == "A"], arr[arr.chain_id == "B"]

d = np.linalg.norm(A.coord[:, None, :] - B.coord[None, :, :], axis=-1)
near = (d <= 5.0).any(axis=1)

cand = {}
for rid in sorted({int(r) for r in A.res_id[near]}):
    m = A.res_id == rid
    name = str(A.res_name[m][0])
    sc_names = [str(a) for a in A.atom_name[m & near] if str(a) not in BB]
    if not sc_names:
        continue  # backbone-only contact: poor hotspot
    sc = m & ~np.isin(A.atom_name, list(BB))
    cand[rid] = {
        "name": name,
        "centroid": A.coord[sc].mean(axis=0),
        "contact_sc": sorted(set(sc_names)),
        "n_heavy": int(m.sum()),
        "expected": EXPECTED.get(name),
        "min_d": float(d[m].min()),
    }

ids = sorted(cand)
X = np.array([cand[i]["centroid"] for i in ids])
print(f"side-chain-contacting candidates: {len(ids)} -> {ids}\n")

# Farthest-point sampling, seeded at the residue nearest the epitope centroid.
start = int(np.argmin(np.linalg.norm(X - X.mean(axis=0), axis=1)))
chosen = [start]
while len(chosen) < npick:
    dm = np.linalg.norm(X[:, None, :] - X[chosen][None, :, :], axis=-1).min(axis=1)
    dm[chosen] = -1
    chosen.append(int(np.argmax(dm)))

sel = sorted(ids[c] for c in chosen)
print(f"{'auth':>5} {'aa':>4} {'minD':>6} {'heavy':>7}  contact side-chain atoms")
for rid in sel:
    c = cand[rid]
    flag = "" if c["n_heavy"] == c["expected"] else f"  ** INCOMPLETE {c['n_heavy']}/{c['expected']} **"
    print(f"{rid:>5} {c['name']:>4} {c['min_d']:>6.2f} {c['n_heavy']:>3}/{c['expected']:<3}  "
          f"{','.join(c['contact_sc'])}{flag}")

P = np.array([cand[i]["centroid"] for i in sel])
pd_ = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=-1)
iu = np.triu_indices(len(sel), 1)
print(f"\nspread of CHOSEN set  : min pairwise {pd_[iu].min():.1f} A, "
      f"mean {pd_[iu].mean():.1f} A, max {pd_[iu].max():.1f} A")

F = np.array([cand[i]["centroid"] for i in (56, 115, 123) if i in cand])
fd = np.linalg.norm(F[:, None, :] - F[None, :, :], axis=-1)
iuf = np.triu_indices(len(F), 1)
print(f"spread of FOCUSED 3   : min pairwise {fd[iuf].min():.1f} A, "
      f"mean {fd[iuf].mean():.1f} A, max {fd[iuf].max():.1f} A")
