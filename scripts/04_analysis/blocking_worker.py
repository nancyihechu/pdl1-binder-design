#!/usr/bin/env python
"""BLOCKING TEST -- does the design physically prevent PD-1 from binding PD-L1?

The epitope spot count (Phase 8D/10) only asks whether a binder TOUCHES residues that
PD-1 also touches.  This asks the competitive question directly: put the design and the
real PD-1 in one frame and see whether they can coexist.

METHOD
  1. Superimpose the design's PD-L1 chain onto 4ZQK author chain A, on backbone
     N,CA,C,O, matched POSITIONALLY within the chain (never by residue number -- the
     design target is renumbered 1-115 while the crystal carries author 18-132; matching
     by number was the Phase 8B/6D bug class).  Report that RMSD: PD-L1 is held by
     C_CRDGRP conditioning so it must be near zero.
  2. Apply the SAME rigid transform to the binder.  The binder and 4ZQK chain B (PD-1)
     are now in one frame.
  3. EVERYTHING is then measured against ONE reference PD-L1 -- the crystal's chain A --
     so the native and the designed burial of each epitope residue are computed on
     identical atoms and are directly comparable.

MEASURES
  1. clashes   heavy-atom binder<->PD-1 pairs at < 2.5 A ; contacts at < 4.0 A.
               2.5 A is below any acceptable heavy-atom contact (a C-C van der Waals
               minimum is ~3.4 A, the shortest real H-bond ~2.6 A), so a pair under it is
               a steric impossibility, not a close contact.  4.0 A is the conventional
               heavy-atom contact shell.
  2. occlusion of the surface PD-1 buries on PD-L1 in 4ZQK, how much does the binder bury
               instead?  Per PD-1 ATOM i:
                  bnat[i]  = SASA(PD-1 alone) - SASA(PD-1 in 4ZQK A+B)   (native burial)
                  bbind[i] = SASA(PD-1 alone) - SASA(PD-1 + transformed binder)
               occl_frac     = sum_i min(bbind[i], bnat[i]) / sum_i bnat[i]   over atoms
                               with bnat[i] > 0, i.e. the fraction of PD-1's OWN binding
                               surface that the binder covers.  Bounded [0,1].
               occl_frac_raw = sum_i bbind[i] / sum_i bnat[i], unbounded, reported too
                               because it exceeds 1 when the binder buries that same
                               surface MORE deeply than PD-L1 did.
               This is the blocking number.
  3. epitope   of the 22 PD-L1 epitope residues, how many does the binder bury too deeply
     blocked   for PD-1 to reach?  Per epitope residue r, on crystal chain A:
                  anat[r]  = area of r buried by PD-1 in 4ZQK
                  abind[r] = area of r buried by the transformed binder
               r is blocked if anat[r] > 1.0 A^2 (so the denominator means something) and
               abind[r] >= 0.5 * anat[r] -- the binder takes at least half the surface
               PD-1 used.  The 1.0 A^2 floor is why the denominator is reported too.
  4. call      see work/blocking/analyse.py; the threshold is chosen from the joint
               distribution of occlusion and hard clashes, not asserted here.

CAVEAT, carried from the reference row: 4ZQK chain A is missing side-chain heavy atoms
for 13 residues, one of them the interface residue ARG125 (7/11 atoms present).  Both
anat and abind are computed on those same incomplete atoms, so each is a slight
UNDER-estimate and their ratio is fair; the absolute areas are not.

SASA conventions are freesasa 2.2.1 defaults, identical to work/physics/physics_worker.py:
Lee & Richards, probe 1.4 A, 20 slices, ProtOr radii (Tsai et al. 1999 JMB 290:253).
No hydrogens anywhere.
"""
import sys, csv, json
from multiprocessing import Pool
import numpy as np
import freesasa
from biotite.structure import (filter_amino_acids, get_residues, get_residue_starts,
                               superimpose, rmsd)
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile

ROOT = "/path/to/PROJECT5"
CIF4Z = f"{ROOT}/downloads/4zqk/4zqk.cif"
TARGET_SEQ = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
              "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
EPITOPE_AUTH = [18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
CLASH_D, CONTACT_D = 2.5, 4.0
BLOCK_RES_FRAC, ANAT_FLOOR = 0.5, 1.0
BB = ("N", "CA", "C", "O")


def load(path):
    arr = (PDBFile.read(path).get_structure(model=1) if path.endswith((".pdb", ".ent"))
           else get_structure(CIFFile.read(path), model=1, use_author_fields=True))
    return arr[filter_amino_acids(arr) & (arr.element != "H")]


def sasa(arr):
    s = freesasa.Structure()
    for i in range(arr.array_length()):
        nm = str(arr.atom_name[i])
        s.addAtom(f"{nm:<4s}"[:4] if len(nm) == 4 else f" {nm:<3s}",
                  str(arr.res_name[i]), int(arr.res_id[i]), str(arr.chain_id[i]),
                  float(arr.coord[i, 0]), float(arr.coord[i, 1]), float(arr.coord[i, 2]))
    r = freesasa.calc(s, freesasa.Parameters())
    return np.array([r.atomArea(i) for i in range(s.nAtoms())])


def res_bb(a):
    """backbone N,CA,C,O per residue IN CHAIN ORDER; None where any of the four is absent."""
    st = get_residue_starts(a, add_exclusive_stop=True)
    out = []
    for k in range(len(st) - 1):
        seg = a[st[k]:st[k + 1]]
        d = {str(n): seg.coord[j] for j, n in enumerate(seg.atom_name)}
        out.append(np.array([d[x] for x in BB]) if all(x in d for x in BB) else None)
    return out


def res_groups(a):
    """list of (res_id, atom index slice) in chain order."""
    st = get_residue_starts(a, add_exclusive_stop=True)
    return [(int(a.res_id[st[k]]), slice(st[k], st[k + 1])) for k in range(len(st) - 1)]


# ---------- the crystal reference, computed once ----------
X = load(CIF4Z)
XA = X[X.chain_id == "A"]
XB = X[X.chain_id == "B"]
_, nmA = get_residues(XA)
assert "".join(AA3.get(str(x), "X") for x in nmA) == TARGET_SEQ, "4ZQK chain A is not the target"
XB = XB.copy(); XB.chain_id[:] = "P"          # PD-1 -> chain P, so a binder called B cannot collide

XA_BB = res_bb(XA)
assert len(XA_BB) == 115 and all(v is not None for v in XA_BB), "crystal chain A backbone incomplete"
XA_BB_ARR = np.concatenate(XA_BB)             # 115*4 x 3, residue order

sA_alone = sasa(XA)
sB_alone = sasa(XB)
_cx = XA + XB
s_cx = sasa(_cx)
nA = XA.array_length()
BNAT = sB_alone - s_cx[nA:]                   # per PD-1 atom, native burial
BNAT = np.clip(BNAT, 0, None)
NAT_MASK = BNAT > 0.0
BNAT_TOT = float(BNAT[NAT_MASK].sum())

A_RES = res_groups(XA)
A_NAT_BY_RES = {}
_a_nat_atom = np.clip(sA_alone - s_cx[:nA], 0, None)
for rid, sl in A_RES:
    A_NAT_BY_RES[rid] = float(_a_nat_atom[sl].sum())
EP_DENOM = sorted(r for r in EPITOPE_AUTH if A_NAT_BY_RES.get(r, 0.0) > ANAT_FLOOR)
XB_COORD = XB.coord


def one(arg):
    did, st, path = arg
    try:
        arr = load(path)
        chains = sorted(set(str(c) for c in arr.chain_id))
        seqs, nres = {}, {}
        for c in chains:
            ids, nmz = get_residues(arr[arr.chain_id == c])
            nres[c] = len(ids)
            seqs[c] = "".join(AA3.get(str(x), "X") for x in nmz)
        tgt = [c for c in chains if seqs[c] == TARGET_SEQ]
        if not tgt:
            best = max(chains, key=lambda c: sum(a == b for a, b in zip(seqs[c], TARGET_SEQ)))
            tgt = [best] if nres[best] == 115 else []
        bnd = [c for c in chains if c not in tgt]
        if len(tgt) != 1 or len(bnd) != 1:
            return {"design_id": did, "set": st, "err": f"chains {chains} tgt {tgt} bnd {bnd}"}
        T, B = tgt[0], bnd[0]
        at = arr[arr.chain_id == T]
        ab = arr[arr.chain_id == B].copy()
        ab.chain_id[:] = "Z"

        # ---- 1. superimpose the design's PD-L1 onto crystal chain A, positionally ----
        tb = res_bb(at)
        if len(tb) != 115:
            return {"design_id": did, "set": st, "err": f"target has {len(tb)} residues"}
        keep = [i for i in range(115) if tb[i] is not None]
        mob = np.concatenate([tb[i] for i in keep])
        fix = np.concatenate([XA_BB[i] for i in keep])
        fitted, tf = superimpose(fix, mob)
        sup_rmsd = float(rmsd(fix, fitted))
        n_bb = int(mob.shape[0])

        abt = ab.copy()
        abt.coord = tf.apply(ab.coord)

        # ---- 2. clashes and contacts against the real PD-1 ----
        d = np.linalg.norm(abt.coord[:, None, :] - XB_COORD[None, :, :], axis=2)
        n_clash = int((d < CLASH_D).sum())
        n_contact = int((d < CONTACT_D).sum())
        mind = float(d.min())
        pd1_res_contacted = len(set(int(x) for x in XB.res_id[np.where((d < CONTACT_D).any(axis=0))[0]]))

        # ---- 3. occlusion of PD-1's own binding surface ----
        cxBZ = XB + abt
        sBZ = sasa(cxBZ)[:XB.array_length()]
        bbind = np.clip(sB_alone - sBZ, 0, None)
        occl = float(np.minimum(bbind[NAT_MASK], BNAT[NAT_MASK]).sum() / BNAT_TOT)
        occl_raw = float(bbind[NAT_MASK].sum() / BNAT_TOT)

        # ---- 4. epitope residues buried beyond PD-1's reach ----
        cxAZ = XA + abt
        sAZ = sasa(cxAZ)[:nA]
        abind_atom = np.clip(sA_alone - sAZ, 0, None)
        blocked, ep_cov = [], 0
        for rid, sl in A_RES:
            if rid not in EPITOPE_AUTH:
                continue
            an = A_NAT_BY_RES[rid]
            if an <= ANAT_FLOOR:
                continue
            ab_r = float(abind_atom[sl].sum())
            if ab_r > 0.0:
                ep_cov += 1
            if ab_r >= BLOCK_RES_FRAC * an:
                blocked.append(rid)

        return {"design_id": did, "set": st,
                "sup_rmsd": round(sup_rmsd, 4), "n_bb_atoms": n_bb,
                "n_clash_2p5": n_clash, "n_contact_4p0": n_contact,
                "min_dist_binder_pd1": round(mind, 3),
                "pd1_residues_contacted": pd1_res_contacted,
                "occl_frac": round(occl, 5), "occl_frac_raw": round(occl_raw, 5),
                "n_epitope_blocked": len(blocked), "epitope_denom": len(EP_DENOM),
                "n_epitope_touched": ep_cov,
                "blocked_ids": ";".join(str(x) for x in blocked)}
    except Exception as e:
        return {"design_id": did, "set": st, "err": f"{type(e).__name__}: {e}"}


COLS = ["set", "design_id", "sup_rmsd", "n_bb_atoms", "n_clash_2p5", "n_contact_4p0",
        "min_dist_binder_pd1", "pd1_residues_contacted", "occl_frac", "occl_frac_raw",
        "n_epitope_blocked", "epitope_denom", "n_epitope_touched", "blocked_ids"]

if __name__ == "__main__":
    out_csv, nproc = sys.argv[1], int(sys.argv[2])
    print(f"crystal reference: PD-1 native buried area {BNAT_TOT:.1f} A^2 over "
          f"{int(NAT_MASK.sum())} atoms; epitope denominator {len(EP_DENOM)}/22 "
          f"(residues with native burial > {ANAT_FLOOR} A^2)")
    print("epitope residues with native burial <= floor, hence excluded:",
          sorted(set(EPITOPE_AUTH) - set(EP_DENOM)))
    jobs = [(r["design_id"], r["set"], r["measure_path"])
            for r in csv.DictReader(open(f"{ROOT}/work/physics/sets.csv"))]
    print(f"{len(jobs)} designs")
    with Pool(nproc) as p:
        res = p.map(one, jobs, chunksize=8)
    errs = [r for r in res if "err" in r]
    ok = [r for r in res if "err" not in r]
    print(f"ok {len(ok)}  failed {len(errs)}")
    for e in errs[:10]:
        print("  FAIL", e["set"], e["design_id"], e["err"])
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        for r in ok:
            w.writerow(r)
    print("wrote", out_csv)
