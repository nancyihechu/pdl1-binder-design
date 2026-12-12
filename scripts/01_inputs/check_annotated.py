#!/usr/bin/env python
"""Verify what the materialized annotated CIF actually conditions.

Reads the condition_* columns the repo's writer emitted and reports which
residues/atoms carry hotspot, sequence and coordinate-group conditioning.

Usage: python check_annotated.py <annotated.cif>
"""
import sys
from collections import defaultdict

from biotite.structure.io.pdbx import CIFFile

path = sys.argv[1]
cif = CIFFile.read(path)
blk = cif.block
site = blk["atom_site"]

cols = {k: site[k].as_array(str) for k in site.keys()}


def col(name):
    return cols.get(name)


chain = col("label_asym_id")
comp = col("label_comp_id")
lseq = col("label_seq_id")
aseq = col("auth_seq_id")
atom = col("label_atom_id")
hot = col("condition_hotspot_1_atom")
seq = col("condition_sequence_1_residue")
grp = col("condition_CoordinateGroup_1_atom")
segmin = col("annotation_expsegmin_1_residue")
segmax = col("annotation_expsegmax_1_residue")

n = len(chain)
print(f"file  : {path}")
print(f"atoms : {n}")
print(f"chains: {sorted(set(chain))}")

print("\nper-chain summary")
for ch in sorted(set(chain)):
    m = [i for i in range(n) if chain[i] == ch]
    res = sorted({(lseq[i], comp[i]) for i in m}, key=lambda t: (t[0].isdigit() and int(t[0]) or 0))
    comps = {comp[i] for i in m}
    print(
        f"  chain {ch}: {len(m)} atoms, {len(res)} residues, "
        f"label_seq {lseq[m[0]]}..{lseq[m[-1]]}, auth_seq {aseq[m[0]]}..{aseq[m[-1]]}"
    )
    if len(comps) <= 3:
        print(f"    comps: {sorted(comps)}")


def truthy(v):
    return v not in (".", "?", "", "0", "false", "False", "0.0")


print("\nHOTSPOT-conditioned atoms (condition_hotspot_1_atom set):")
byres = defaultdict(list)
for i in range(n):
    if hot is not None and truthy(hot[i]):
        byres[(chain[i], lseq[i], aseq[i], comp[i])].append((atom[i], hot[i]))
if not byres:
    print("  NONE")
for k in sorted(byres, key=lambda t: int(t[1]) if t[1].isdigit() else 0):
    ch, ls, as_, cp = k
    atoms = ", ".join(f"{a}={v}" for a, v in sorted(byres[k]))
    print(f"  chain {ch} label_seq {ls} (auth {as_}) {cp}: {atoms}")

print("\nSEQUENCE-conditioned residues (condition_sequence_1_residue set):")
s = defaultdict(set)
for i in range(n):
    if seq is not None and truthy(seq[i]):
        s[chain[i]].add(lseq[i])
for ch in sorted(s):
    v = sorted(s[ch], key=lambda x: int(x) if x.isdigit() else 0)
    print(f"  chain {ch}: {len(v)} residues, {v[0]}..{v[-1]}")
if not s:
    print("  NONE")

print("\nCOORDINATE-GROUP atoms (condition_CoordinateGroup_1_atom set):")
g = defaultdict(lambda: defaultdict(set))
gatoms = defaultdict(set)
for i in range(n):
    if grp is not None and truthy(grp[i]):
        g[grp[i]][chain[i]].add(lseq[i])
        gatoms[grp[i]].add(atom[i])
for gid in sorted(g):
    for ch in sorted(g[gid]):
        v = sorted(g[gid][ch], key=lambda x: int(x) if x.isdigit() else 0)
        print(
            f"  group {gid} chain {ch}: {len(v)} residues {v[0]}..{v[-1]}, "
            f"atom names = {sorted(gatoms[gid])}"
        )
if not g:
    print("  NONE")

print("\nEXPANDABLE SEGMENT (binder) length bounds:")
seen = set()
for i in range(n):
    if segmin is not None and truthy(segmin[i]):
        key = (chain[i], lseq[i], comp[i], segmin[i], segmax[i])
        if key not in seen:
            seen.add(key)
for k in sorted(seen, key=lambda t: int(t[1]) if t[1].isdigit() else 0):
    print(f"  chain {k[0]} label_seq {k[1]} {k[2]}: min={k[3]} max={k[4]}")
if not seen:
    print("  NONE")
