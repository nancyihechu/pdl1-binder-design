#!/usr/bin/env python
"""CONTACT MOLECULAR SURFACE for every row of work/physics/sets.csv plus the 4ZQK reference.

CMS IS NOT SHAPE COMPLEMENTARITY.  Lawrence & Colman's sc (1993, JMB 234:946-950) is a
dimensionless 0-1 correlation of surface normals; CMS is a distance-weighted AREA in A^2,
  CMS = sum_i area_i * exp(-w * dist_i^2),
summed over molecular-surface dots on one side, weighted by distance to the nearest dot on
the other.  They answer different questions and do not convert into one another.

Implementation: the repo's own port, RFD4-Proteina/src/rfproteina/metrics/physics/contact_ms
(NumPy/Connolly backend, default device=None), radii from Lawrence & Colman 1993.  Nothing
was installed for this.  PyRosetta -- and therefore sc itself -- is absent from this cluster
and needs a licence this account does not hold (Phase 10 Part D).

Two values per complex, both reported because they are not equal:
  cms_binder_side  dots on the BINDER surface weighted by proximity to the target.  This is
                   the orientation the binder-design field uses (Cao et al. 2022,
                   Nature 605:551-560, which replaced sc with contact molecular surface
                   because sc returns one number with no per-atom attribution and is
                   insensitive to interface SIZE).
  cms_target_side  the mirror: dots on the target surface weighted by proximity to the binder.
"""
import os, sys, csv, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
from multiprocessing import Pool
import numpy as np
import torch
torch.set_num_threads(1)
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile
from rfproteina.metrics.physics.contact_ms import calculate_contact_ms, extract_cms_inputs

ROOT = "/path/to/PROJECT5"
TARGET_SEQ = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
              "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}


def load(path):
    if path.endswith(".pdb") or path.endswith(".ent"):
        arr = PDBFile.read(path).get_structure(model=1)
    else:
        arr = get_structure(CIFFile.read(path), model=1, use_author_fields=True)
    return arr[filter_amino_acids(arr) & (arr.element != "H")]


def one(arg):
    key, path = arg
    try:
        arr = load(path)
        chains = sorted(set(arr.chain_id)); seqs = {}; nres = {}
        for c in chains:
            ids, nm = get_residues(arr[arr.chain_id == c]); nres[c] = len(ids)
            seqs[c] = "".join(AA3.get(str(x), "X") for x in nm)
        tgt = [c for c in chains if seqs[c] == TARGET_SEQ]
        if not tgt:
            best = max(chains, key=lambda c: sum(a == b for a, b in zip(seqs[c], TARGET_SEQ)))
            tgt = [best] if nres[best] == 115 else []
        bnd = [c for c in chains if c not in tgt]
        if len(tgt) != 1 or len(bnd) != 1:
            return {"key": key, "err": f"chains {chains} tgt {tgt} bnd {bnd}"}
        bx, br = extract_cms_inputs(arr, arr.chain_id == bnd[0])
        tx, tr = extract_cms_inputs(arr, arr.chain_id == tgt[0])
        cms_t, _, calc = calculate_contact_ms(bx, br, tx, tr)
        cms_b, _ = calc.compute_contact_ms(target_side=False)
        return {"key": key, "err": "", "cms_binder_side": round(float(cms_b), 3),
                "cms_target_side": round(float(cms_t), 3),
                "cms_n_binder_atoms": int(len(bx)), "cms_n_target_atoms": int(len(tx))}
    except Exception as e:
        return {"key": key, "err": repr(e)}


if __name__ == "__main__":
    out_csv = sys.argv[1]
    shard, nshard = int(sys.argv[2]), int(sys.argv[3])
    rows = list(csv.DictReader(open(f"{ROOT}/work/physics/sets.csv")))
    jobs = [(f'{r["set"]}|{r["design_id"]}', r["measure_path"]) for r in rows]
    jobs.append(("REF|4zqk_crystal_PD1", f"{ROOT}/downloads/4zqk/4zqk.cif"))
    mine = jobs[shard::nshard]
    # RESUMABLE: the first submission (20084871) timed out at 2 h having written NOTHING,
    # because the CSV was only produced at the end -- the same way a dying rfd4-evaluate task
    # loses metrics for work it had already done (Job 2).  Now each result is appended as it
    # is produced and an existing file is read back and skipped.
    done = set()
    if os.path.exists(out_csv):
        with open(out_csv) as fh:
            done = {r["key"] for r in csv.DictReader(fh)}
    todo = [j for j in mine if j[0] not in done]
    print(f"shard {shard}/{nshard}: {len(mine)} assigned, {len(done)} already done, "
          f"{len(todo)} to do", flush=True)
    COLS = ["key", "err", "cms_binder_side", "cms_target_side",
            "cms_n_binder_atoms", "cms_n_target_atoms"]
    fresh = not done
    with open(out_csv, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        if fresh:
            w.writeheader(); fh.flush()
        nbad = 0
        for i, j in enumerate(todo, 1):
            r = one(j)
            if r.get("err"):
                nbad += 1
                print("  FAIL", r["key"], r["err"], flush=True)
            w.writerow(r); fh.flush()
            if i % 25 == 0:
                print(f"  {i}/{len(todo)}", flush=True)
    print(f"shard {shard} finished: {len(todo)-nbad} ok, {nbad} failed -> {out_csv}", flush=True)
