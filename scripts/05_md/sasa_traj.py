#!/usr/bin/env python
"""Interface buried area over an MD trajectory, on the PHASE 10 CONVENTION so the
numbers are comparable with work/physics/bothpass_physics.csv.

Convention, identical to work/physics/physics_worker.py:
  freesasa 2.2.1 defaults -- Lee & Richards, probe 1.4 A, 20 slices, 100 test points --
  and freesasa's own default ProtOr radii (Tsai et al. 1999 JMB 290:253).
  bsa_total  = SASA(target alone) + SASA(binder alone) - SASA(complex), summed over
               every atom: the area buried on BOTH partners (Rosetta's dSASA).
  bsa_binder = the binder's share of that sum.
Two differences from Phase 10, both stated rather than hidden:
  (1) hydrogens are present in an MD frame and are REMOVED here (gmx group ProtHeavy),
      so the input is heavy-atom only exactly as the refolded CIFs were;
  (2) GROMACS gives the C-terminus two oxygens named OC1/OC2; they are renamed O/OXT
      so freesasa's classifier recognises them.  Two extra atoms per chain, applied
      identically to every system and frame.
Radii are taken ONCE from a freesasa.Structure built on frame 0 (so they are the
classifier's own values) and then reused through freesasa.calcCoord, which runs the
same algorithm with the same Parameters but skips rebuilding the structure per frame.
"""
import json, sys, os, csv
import numpy as np
import freesasa

P5 = "/path/to/PROJECT5"
SCR = "/tmp/scratch/md"
# AMBER/GROMACS atom names that differ from the PDB names freesasa's ProtOr
# classifier knows.  Checked, not guessed: Classifier().radius() returns -1.0 for an
# unknown pair, and every unique pair in every frame is asserted known below.
#   OC1/OC2 : the GROMACS C-terminal oxygen pair          -> O / OXT
#   ILE CD  : AMBER calls ILE's delta carbon CD, PDB CD1.  Left alone freesasa guesses
#             element C and radius 1.700 A, where ProtOr gives CD1 1.880 A -- a silent
#             radius difference against the Phase 10 numbers on every ILE.
REN = {"OC1": "O", "OC2": "OXT"}
REN_RES = {("ILE", "CD"): "CD1"}


def read_group(ndx, name):
    idx, on = [], False
    for ln in open(ndx):
        s = ln.strip()
        if s.startswith("["):
            on = s.strip("[] ").strip() == name
            continue
        if on and s:
            idx += [int(x) for x in s.split()]
    return np.array(idx, dtype=int)


def frames(pdb):
    """yield (model_no, Nx3 float array) from a multi-model PDB; also returns the
    atom metadata of the first model."""
    meta, coords, mno = [], [], 0
    first = True
    with open(pdb) as f:
        for ln in f:
            if ln.startswith("MODEL"):
                mno = int(ln.split()[1]); coords = []
            elif ln.startswith(("ATOM", "HETATM")):
                coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
                if first:
                    meta.append((ln[12:16].strip(), ln[17:20].strip(),
                                 int(ln[22:26]), ln[21]))
            elif ln.startswith("ENDMDL"):
                first = False
                yield mno, np.asarray(coords, dtype=float), meta


def one(sysname, rep, dt_ps):
    pdb = f"{SCR}/{sysname}/r{rep}/prot_noh.pdb"
    meta_all = json.load(open(f"{P5}/work/md/analysis/ndx/index_meta.json"))[sysname]
    heavy = read_group(f"{P5}/work/md/analysis/ndx/{sysname}_prot.ndx", "ProtHeavy")
    b0, b1 = meta_all["binder_atom_range"]
    is_binder = (heavy >= b0) & (heavy <= b1)
    assert is_binder.sum() == meta_all["n_heavy_binder"], (is_binder.sum(),)

    gen = frames(pdb)
    mno, xyz0, meta = next(gen)
    assert len(meta) == len(heavy), (len(meta), len(heavy))

    # radii once, from the classifier, via a real Structure on frame 0
    s = freesasa.Structure()
    def fix(rn, nm):
        return REN_RES.get((rn, nm), REN.get(nm, nm))

    cls = freesasa.Classifier()
    unknown = sorted({(rn, fix(rn, nm)) for nm, rn, _, _ in meta
                      if cls.radius(rn, fix(rn, nm)) <= 0})
    assert not unknown, f"atom names unknown to the ProtOr classifier: {unknown}"

    for (nm, rn, ri, ch), c in zip(meta, xyz0):
        nm = fix(rn, nm)
        s.addAtom(f" {nm:<3s}" if len(nm) < 4 else nm, rn, ri, ch,
                  float(c[0]), float(c[1]), float(c[2]))
    radii = np.array([s.radius(i) for i in range(s.nAtoms())])
    assert (radii > 0).all(), f"{(radii <= 0).sum()} atoms got radius 0"
    # cross-check: calcCoord on frame 0 must reproduce calc(Structure) on frame 0
    r_struct = freesasa.calc(s, freesasa.Parameters()).totalArea()
    r_coord = freesasa.calcCoord(xyz0.flatten().tolist(), radii.tolist(),
                                 freesasa.Parameters()).totalArea()
    assert abs(r_struct - r_coord) < 1e-6, (r_struct, r_coord)

    rb, rt = radii[is_binder].tolist(), radii[~is_binder].tolist()
    rows = []

    def dsasa(xyz):
        cx = freesasa.calcCoord(xyz.flatten().tolist(), radii.tolist())
        a_cx = np.array([cx.atomArea(i) for i in range(len(radii))])
        bo = freesasa.calcCoord(xyz[is_binder].flatten().tolist(), rb)
        to = freesasa.calcCoord(xyz[~is_binder].flatten().tolist(), rt)
        alone = np.empty_like(a_cx)
        alone[is_binder] = [bo.atomArea(i) for i in range(len(rb))]
        alone[~is_binder] = [to.atomArea(i) for i in range(len(rt))]
        d = alone - a_cx
        return float(d.sum()), float(d[is_binder].sum())

    tot, bnd = dsasa(xyz0)
    rows.append((0.0, tot, bnd))
    for mno, xyz, _ in gen:
        tot, bnd = dsasa(xyz)
        rows.append(((mno - 1) * dt_ps, tot, bnd))

    out = f"{P5}/work/md/analysis/xvg/{sysname}_r{rep}_bsa.csv"
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["time_ps", "bsa_total_A2", "bsa_binder_A2"])
        for t, a, b in rows:
            w.writerow([f"{t:.1f}", f"{a:.2f}", f"{b:.2f}"])
    return dict(system=sysname, rep=rep, n_frames=len(rows), n_heavy=len(radii),
                n_heavy_binder=int(is_binder.sum()),
                bsa_total_t0=round(rows[0][1], 2), out=out,
                frame0_total_sasa=round(r_struct, 2))


if __name__ == "__main__":
    print(json.dumps(one(sys.argv[1], int(sys.argv[2]), float(sys.argv[3]))))
