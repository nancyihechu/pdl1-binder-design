#!/usr/bin/env python
"""Verify the MODELLER model and renumber it back to author numbering.
Checks, all asserted:
  - 229 residues, chains A=115 (auth 18-132) and B=114 (auth 33-146)
  - no missing heavy atoms anywhere (the point of the exercise)
  - backbone RMSD over the 221 CRYSTAL-RESOLVED residues < 0.5 A, i.e. MODELLER filled
    the gaps without moving the experimental coordinates
  - both disulfides intact
  - the 8 built loop residues (auth 85-92 of chain B) present and complete
  - ARG125 of PD-L1, the one interface residue with a missing side chain, now complete
"""
import numpy as np, sys
from biotite.structure.io.pdb import PDBFile
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure import (filter_amino_acids, get_residue_starts, superimpose, rmsd)
ROOT="/path/to/PROJECT5"
EXP={"ALA":"N CA C O CB","ARG":"N CA C O CB CG CD NE CZ NH1 NH2","ASN":"N CA C O CB CG OD1 ND2",
 "ASP":"N CA C O CB CG OD1 OD2","CYS":"N CA C O CB SG","GLN":"N CA C O CB CG CD OE1 NE2",
 "GLU":"N CA C O CB CG CD OE1 OE2","GLY":"N CA C O","HIS":"N CA C O CB CG ND1 CD2 CE1 NE2",
 "ILE":"N CA C O CB CG1 CG2 CD1","LEU":"N CA C O CB CG CD1 CD2","LYS":"N CA C O CB CG CD CE NZ",
 "MET":"N CA C O CB CG SD CE","PHE":"N CA C O CB CG CD1 CD2 CE1 CE2 CZ","PRO":"N CA C O CB CG CD",
 "SER":"N CA C O CB OG","THR":"N CA C O CB OG1 CG2",
 "TRP":"N CA C O CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
 "TYR":"N CA C O CB CG CD1 CD2 CE1 CE2 CZ OH","VAL":"N CA C O CB CG1 CG2"}
best = open(f"{ROOT}/work/md/prep/best_model.txt").read().strip()
m = PDBFile.read(f"{ROOT}/work/md/prep/{best}").get_structure(model=1)
m = m[filter_amino_acids(m) & (m.element != "H")]
st = get_residue_starts(m, add_exclusive_stop=True)
print(f"model {best}: {len(st)-1} residues, {m.array_length()} heavy atoms")
assert len(st)-1 == 229, len(st)-1

# renumber: chain order in the model is A then B, continuous 1..229
newid = np.empty(m.array_length(), dtype=int)
newch = np.empty(m.array_length(), dtype="U1")
nA = 0
for k in range(len(st)-1):
    sl = slice(st[k], st[k+1])
    if k < 115: newid[sl] = 18 + k;        newch[sl] = "A"
    else:       newid[sl] = 33 + (k-115);  newch[sl] = "B"
m.res_id = newid; m.chain_id = newch
cnt = {c: len({int(x) for x in m.res_id[m.chain_id==c]}) for c in ("A","B")}
print("after renumber:", cnt, "A range", m.res_id[m.chain_id=="A"].min(), "-", m.res_id[m.chain_id=="A"].max(),
      "B range", m.res_id[m.chain_id=="B"].min(), "-", m.res_id[m.chain_id=="B"].max())
assert cnt=={"A":115,"B":114}

# completeness
bad=[]
st = get_residue_starts(m, add_exclusive_stop=True)
for k in range(len(st)-1):
    seg=m[st[k]:st[k+1]]
    d=set(EXP[str(seg.res_name[0])].split())-{str(x) for x in seg.atom_name}
    if d: bad.append((str(seg.chain_id[0]),int(seg.res_id[0]),str(seg.res_name[0]),sorted(d)))
print("residues still missing heavy atoms:", len(bad), bad[:5])
assert not bad, bad

# RMSD vs the crystal over resolved residues only
x = get_structure(CIFFile.read(f"{ROOT}/downloads/4zqk/4zqk.cif"), model=1, use_author_fields=True)
x = x[filter_amino_acids(x) & (x.element!="H")]
BB=("N","CA","C","O")
def bbmap(a):
    out={}
    s=get_residue_starts(a, add_exclusive_stop=True)
    for k in range(len(s)-1):
        g=a[s[k]:s[k+1]]
        for j,n in enumerate(g.atom_name):
            if str(n) in BB: out[(str(g.chain_id[0]), int(g.res_id[0]), str(n))]=g.coord[j]
    return out
MB, XB = bbmap(m), bbmap(x)
keys=sorted(set(MB)&set(XB))
fix=np.array([XB[k] for k in keys]); mob=np.array([MB[k] for k in keys])
fit,tf = superimpose(fix,mob); r=float(rmsd(fix,fit))
print(f"backbone atoms matched to the crystal: {len(keys)} ({len(keys)//4} residues of 221 resolved)")
print(f"backbone RMSD model vs crystal (resolved only): {r:.4f} A")
assert r < 0.5, r

# disulfides
for ch,a,b in (("A",40,114),("B",54,123)):
    s=m[(m.chain_id==ch)]
    g=lambda rid: s.coord[(s.res_id==rid)&(s.atom_name=="SG")][0]
    d=float(np.linalg.norm(g(a)-g(b)))
    print(f"  CYS{a}-CYS{b} chain {ch}: SG-SG {d:.2f} A")
    assert d < 2.5, d

# the built loop and ARG125
loop=sorted({int(r) for r in m.res_id[(m.chain_id=="B")]} & set(range(85,93)))
print("built loop residues present (chain B 85-92):", loop); assert loop==list(range(85,93))
a125=m[(m.chain_id=="A")&(m.res_id==125)]
print("PD-L1 ARG125 atoms now:", sorted(str(x) for x in a125.atom_name))
assert len(a125)==11

pf=PDBFile(); pf.set_structure(m); pf.write(f"{ROOT}/work/md/prep/4zqk_complete.pdb")
print(f"\nwrote work/md/prep/4zqk_complete.pdb  {m.array_length()} heavy atoms "
      f"(crystal had 1650, so {m.array_length()-1650} built: 47 PD-L1 side chain + 54 PD-1 side chain + loop)")
