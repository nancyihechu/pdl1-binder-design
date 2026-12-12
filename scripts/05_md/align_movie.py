#!/usr/bin/env python
"""Put the design's trajectory into the SAME coordinate frame as 4ZQK's, so one
camera serves both panels of the side-by-side movie.

Each trajectory is already fitted on its OWN target backbone (gmx trjconv
-fit rot+trans), so PD-L1 is stationary within each; the two references differ only by
one rigid body transform.  That transform is computed ONCE, by Kabsch superposition of
the design's frame-0 PD-L1 backbone onto 4ZQK's frame-0 PD-L1 backbone (461 atoms,
atom-for-atom: both systems carry the identical 115-residue chain built by the same
force field), and applied unchanged to every atom of every frame.  No per-frame fitting,
so the motion in the movie is the real motion.
"""
import sys
import numpy as np

P5 = "/path/to/PROJECT5"
S = "/tmp/scratch/md"


def group(ndx, name):
    idx, on = [], False
    for ln in open(ndx):
        t = ln.strip()
        if t.startswith("["):
            on = t.strip("[] ").strip() == name
            continue
        if on and t:
            idx += [int(x) for x in t.split()]
    return np.array(idx) - 1          # 0-based within the protein-only file


def read_pdb(path):
    lines, models, cur = [], [], []
    for ln in open(path):
        if ln.startswith("MODEL"):
            cur = []
        elif ln.startswith(("ATOM", "HETATM")):
            cur.append(ln.rstrip("\n"))
        elif ln.startswith("ENDMDL"):
            models.append(cur)
    return models


def coords(model):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in model])


def kabsch(P, Q):
    """rotation+translation taking P onto Q."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def main(design):
    ref = read_pdb(f"{S}/movie_4zqk.pdb")
    mov = read_pdb(f"{S}/movie_{design}.pdb")
    ia = group(f"{P5}/work/md/analysis/ndx/4zqk_prot.ndx", "TargetBB")
    ib = group(f"{P5}/work/md/analysis/ndx/{design}_prot.ndx", "TargetBB")
    assert len(ia) == len(ib) == 461, (len(ia), len(ib))
    Q = coords(ref[0])[ia]
    P = coords(mov[0])[ib]
    R, t = kabsch(P, Q)
    rms_before = float(np.sqrt(((P - Q) ** 2).sum(1).mean()))
    Pn = (R @ P.T).T + t
    rms_after = float(np.sqrt(((Pn - Q) ** 2).sum(1).mean()))

    out = f"{S}/movie_{design}_aligned.pdb"
    with open(out, "w") as f:
        for k, m in enumerate(mov, 1):
            xyz = (R @ coords(m).T).T + t
            f.write(f"MODEL     {k:4d}\n")
            for ln, c in zip(m, xyz):
                f.write(f"{ln[:30]}{c[0]:8.3f}{c[1]:8.3f}{c[2]:8.3f}{ln[54:]}\n")
            f.write("TER\nENDMDL\n")
    # how far the two PD-L1 copies still differ after the single rigid transform,
    # and how much PD-L1 itself moves inside each movie (it should be small: it was fitted)
    def drift(models, idx):
        c0 = coords(models[0])[idx]
        return max(float(np.sqrt(((coords(m)[idx] - c0) ** 2).sum(1).mean()))
                   for m in models)
    print(f"design={design}  frames={len(mov)}  PD-L1 backbone RMSD to 4ZQK frame 0: "
          f"{rms_before:.2f} A before, {rms_after:.2f} A after the single transform")
    print(f"  PD-L1 backbone max drift within its own movie: "
          f"4zqk {drift(ref, ia):.2f} A, {design} {drift(mov, ib):.2f} A")
    print(f"  wrote {out}")


if __name__ == "__main__":
    main(sys.argv[1])
