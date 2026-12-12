#!/usr/bin/env python
"""Put design 3 (pdl1_71_95_spread_124_job0) into the SAME coordinate frame as the
movie panels, so one camera serves it too.

Design 3 was never simulated -- MD system 4 was dropped because PD-L1's own CYS23-CYS97
is 3.248 A in this design's AF3 refold against 2.036 A in the crystal (Phase 11B/11C).
So the structure rendered here is its **AF3 refolded complex**, a single static
prediction, not an MD frame.  That is the same coordinate set Phases 10, 11 and 13
measured it on.

Frame: one rigid Kabsch transform of this complex's PD-L1 backbone (N,CA,C,O of the 115
residues, IN RESIDUE ORDER -- matched positionally, never by residue number, since the
movie's 4ZQK target carries author numbering 18-132 and this one carries output
numbering 1-115) onto 4ZQK movie frame 0's PD-L1 backbone, applied unchanged to every
atom.  Exactly what align_movie.py does for the trajectories.
"""
import numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile

P5 = "/path/to/PROJECT5"
S = "/tmp/scratch/md"
DID = "pdl1_71_95_spread_124_job0"
SRC = f"{P5}/runs/campaign/71_95_spread/inference_samples/{DID}/{DID}_af3_ppi_refolded.cif"
BB = ("N", "CA", "C", "O")
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
TARGET_SEQ = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
              "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
seq1 = lambda n: "".join(AA3.get(str(x), "X") for x in n)

# ---- 4ZQK movie frame 0: target = the first 1852 atoms (index_meta.json) ----
f0, keep = [], False
for ln in open(f"{S}/movie_4zqk.pdb"):
    if ln.startswith("MODEL"):
        if f0: break
        keep = True
    elif keep and ln.startswith("ATOM"):
        f0.append(ln)
assert len(f0) == 3610, len(f0)
tgt_lines = f0[:1852]
ref, seen = [], []
for ln in tgt_lines:
    nm, ri = ln[12:16].strip(), ln[22:27].strip()
    # GROMACS names the C-terminal carboxyl oxygens OC1/OC2, not O -- which is why the
    # TargetBB index group is 461 atoms and not 115*4=460.  OC1 is the O of that residue.
    if nm == "OC1":
        nm = "O"
    if nm in BB:
        if not seen or seen[-1][0] != ri:
            seen.append((ri, {}))
        seen[-1][1][nm] = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
assert len(seen) == 115, len(seen)
for ri, d in seen:
    assert set(d) == set(BB), (ri, sorted(d))
    ref += [d[n] for n in BB]
REF = np.array(ref)
assert REF.shape == (460, 3), REF.shape

# ---- design 3's AF3 refolded complex ----
a = get_structure(CIFFile.read(SRC), model=1, use_author_fields=True)
a = a[filter_amino_acids(a) & (a.element != "H")]
chains = sorted(set(a.chain_id))
tc = [c for c in chains if seq1(get_residues(a[a.chain_id == c])[1]) == TARGET_SEQ]
bc = [c for c in chains if c not in tc]
assert len(tc) == 1 and len(bc) == 1, (tc, bc)
T, B = a[a.chain_id == tc[0]], a[a.chain_id == bc[0]]
tr = get_residues(T)[0]
assert len(tr) == 115, len(tr)
mov = []
for r in tr:
    sel = T[T.res_id == r]
    d = {n: sel.coord[sel.atom_name == n][0] for n in BB if (sel.atom_name == n).any()}
    assert set(d) == set(BB), (r, sorted(d))
    mov += [d[n] for n in BB]
MOV = np.array(mov)
assert MOV.shape == REF.shape

pc, qc = MOV.mean(0), REF.mean(0)
U, _, Vt = np.linalg.svd((MOV - pc).T @ (REF - qc))
dsign = np.sign(np.linalg.det(Vt.T @ U.T))
R = Vt.T @ np.diag([1, 1, dsign]) @ U.T
t = qc - R @ pc
before = float(np.sqrt(((MOV - REF) ** 2).sum(1).mean()))
after = float(np.sqrt((((R @ MOV.T).T + t - REF) ** 2).sum(1).mean()))

# target FIRST then binder, matching 4zqk's molecule order; ranges printed for the Tcl
out = T + B
out.coord = (R @ out.coord.T).T + t
dst = f"{S}/still_design3_aligned.pdb"
pf = PDBFile(); pf.set_structure(out); pf.write(dst)
h = open(dst).read(6)
assert h.startswith(("ATOM", "CRYST", "HEADER", "MODEL")), repr(h)
nt, nb = T.array_length(), B.array_length()
print(f"source      : {SRC.split('/')[-1]}  (AF3 refold, heavy atoms only)")
print(f"target      : chain {tc[0]}, {len(tr)} res, {nt} atoms, resid "
      f"{int(T.res_id.min())}-{int(T.res_id.max())}")
print(f"binder      : chain {bc[0]}, {len(get_residues(B)[0])} res, {nb} atoms")
print(f"PD-L1 backbone RMSD to 4ZQK movie frame 0: {before:.2f} A before, "
      f"{after:.2f} A after the single transform")
print(f"VMD index ranges -> target 0 to {nt-1} ; binder {nt} to {nt+nb-1}")
print(f"wrote {dst}")
open(f"{S}/design3_ranges.txt", "w").write(f"0 {nt-1} {nt} {nt+nb-1}\n")
