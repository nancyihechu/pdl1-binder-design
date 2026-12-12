#!/usr/bin/env python
"""Turn a design's AF3 REFOLDED complex into an MD-ready PDB, and audit it.

AF3 refolded coordinates, not the designed CIF: every other measurement in this project
(epitope count, Phase 10 physics, CMS, Phase 11 blocking) was made on the refold, so the
simulated structure is the one the reported numbers describe.
Audits, all asserted: the PD-L1 target sequence is byte-identical; no residue is missing
heavy atoms (so nothing needs rebuilding, unlike the 4ZQK crystal); residue numbering is
contiguous within each chain (no chain break for pdb2gmx to bond across); and any
cysteine pair closer than 2.5 A is reported so the disulfide is not a surprise.
    usage: design_to_pdb.py <refolded.cif> <out.pdb>
"""
import sys, itertools
import numpy as np, gemmi
TARGET=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
        "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
# expected heavy-atom count per residue, standard amino acids, no hydrogens
NHEAVY=dict(ALA=5,ARG=11,ASN=8,ASP=8,CYS=6,GLN=9,GLU=9,GLY=4,HIS=10,ILE=8,
            LEU=8,LYS=9,MET=8,PHE=11,PRO=7,SER=6,THR=7,TRP=14,TYR=12,VAL=7)
src,out=sys.argv[1],sys.argv[2]
st=gemmi.read_structure(src); st.setup_entities(); st.remove_alternative_conformations()
st.remove_hydrogens(); st.remove_ligands_and_waters()
while len(st)>1: del st[1]
m=st[0]
seqs={ch.name:gemmi.one_letter_code([r.name for r in ch]) for ch in m}
tgt=[c for c,s in seqs.items() if s.upper()==TARGET]
assert len(tgt)==1, f"target chain not uniquely identified by sequence: {[(c,len(s)) for c,s in seqs.items()]}"
bnd=[c for c in seqs if c not in tgt]
assert len(bnd)==1, f"expected exactly one binder chain, got {bnd}"
T,B=tgt[0],bnd[0]
bad=[]; nres=0; natom=0
for ch in m:
    ids=[r.seqid.num for r in ch]
    assert ids==list(range(ids[0],ids[0]+len(ids))), f"chain {ch.name} numbering not contiguous"
    for r in ch:
        nres+=1; natom+=len(r)
        if r.name in NHEAVY and len(r)!=NHEAVY[r.name]: bad.append(f"{ch.name}/{r.name}{r.seqid.num}:{len(r)}/{NHEAVY[r.name]}")
assert not bad, f"{len(bad)} residues with wrong heavy-atom count: {bad[:6]}"
sg=[(ch.name,r.seqid.num,a.pos) for ch in m for r in ch if r.name=="CYS" for a in r if a.name=="SG"]
ss=[(f"{a[0]}{a[1]}",f"{b[0]}{b[1]}",a[2].dist(b[2])) for a,b in itertools.combinations(sg,2)
    if a[2].dist(b[2])<2.5]
st.setup_entities()
st.write_pdb(out)
print(f"{out}")
print(f"  target chain {T} ({len(seqs[T])} res)   binder chain {B} ({len(seqs[B])} res)")
print(f"  residues {nres}  heavy atoms {natom}   0 residues missing heavy atoms")
print(f"  free SG count {len(sg)}; disulfides <2.5 A: " +
      (", ".join(f'{a}-{b} {d:.2f} A' for a,b,d in ss) if ss else "none"))
