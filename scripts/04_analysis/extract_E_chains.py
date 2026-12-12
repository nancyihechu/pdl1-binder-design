#!/usr/bin/env python
"""Designed binder-only chains for the 932 set-E children, as REAL PDB.

Written with PDBFile, NOT CIFFile: work/7c/extract_binder.py used
`f=CIFFile(); set_structure(f,arr); f.write(dst)` which emits mmCIF content under a .pdb
name, and foldseek's createdb then silently ignored those files (Phase 8C: 6,067 of 9,900
dropped while exiting 0).  Each output is asserted to begin with ATOM/CRYST/HEADE.
Designed coordinates, because every fold count in this project is on the DESIGNED complex.
"""
import sys, csv, os
from multiprocessing import Pool
sys.path.insert(0, "/path/to/PROJECT5/work/physics")
from physics_worker2 import load, AA3, TARGET_SEQ
from biotite.structure import get_residues
from biotite.structure.io.pdb import PDBFile

ROOT = "/path/to/PROJECT5"
OUT = f"{ROOT}/work/physics/chains_E"


def one(job):
    did, src = job
    dst = f"{OUT}/{did}.pdb"
    try:
        if os.path.exists(dst) and open(dst, "rb").read(5)[:4] in (b"ATOM", b"CRYS", b"HEAD"):
            return (did, "")
        a = load(src)
        chains = sorted(set(a.chain_id))
        tgt = [c for c in chains
               if "".join(AA3.get(str(x), "X") for x in get_residues(a[a.chain_id == c])[1])
               == TARGET_SEQ]
        bnd = [c for c in chains if c not in tgt]
        if len(tgt) != 1 or len(bnd) != 1:
            return (did, f"chains {chains} tgt {tgt} bnd {bnd}")
        f = PDBFile(); f.set_structure(a[a.chain_id == bnd[0]]); f.write(dst)
        head = open(dst, "rb").read(5)
        if head[:4] not in (b"ATOM", b"CRYS", b"HEAD"):
            return (did, f"not PDB content: {head!r}")
        return (did, "")
    except Exception as e:
        return (did, repr(e))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    rows = [r for r in csv.DictReader(open(f"{ROOT}/work/physics/sets.csv")) if r["set"] == "E"]
    jobs = [(r["design_id"], r["design_path"]) for r in rows]
    print(f"set E children: {len(jobs)}")
    with Pool(6) as p:
        res = p.map(one, jobs, chunksize=8)
    bad = [r for r in res if r[1]]
    print(f"written/ok {len(res)-len(bad)}  failed {len(bad)}")
    for d, e in bad[:10]:
        print("  FAIL", d, e)
    assert not bad
    print("all set-E binder chains are real PDB content, verified by first 4 bytes")
