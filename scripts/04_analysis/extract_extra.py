#!/usr/bin/env python
"""Binder-only PDB for B2, which is a Job 7 child and therefore NOT one of the 9,900
campaign designs in work/7c/chains_pdb -- the reason it was absent from the first search.
Same route as work/export/fix_chains_pdb.py: target chain identified by SEQUENCE, written
with biotite's PDBFile, first bytes asserted to be real PDB.
Also staged as queries: the two PD-1 chain B structures themselves, as POSITIVE CONTROLS
(crystal vs crystal must return TM = 1.000).
"""
import shutil, sys
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile

P5 = "/path/to/PROJECT5"
OUT = f"{P5}/work/fsearch/extra"
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
TARGET_SEQ = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
              "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
seq1 = lambda n: "".join(AA3.get(str(x), "X") for x in n)

did = "pdl1_96_120_spread_8_job1_generated_rep10_job0"
src = f"{P5}/runs/job7/pd07_s8/inference_samples/{did}/{did}_generated.cif"
a = get_structure(CIFFile.read(src), model=1, use_author_fields=True)
a = a[filter_amino_acids(a) & (a.element != "H")]
chains = sorted(set(a.chain_id))
tgt = [c for c in chains if seq1(get_residues(a[a.chain_id == c])[1]) == TARGET_SEQ]
bnd = [c for c in chains if c not in tgt]
assert len(tgt) == 1 and len(bnd) == 1, (tgt, bnd)
sub = a[a.chain_id == bnd[0]]
dst = f"{OUT}/B2__{did}.pdb"
f = PDBFile(); f.set_structure(sub); f.write(dst)
h = open(dst).read(5)
assert h.startswith(("ATOM", "CRYST", "HEADE")), repr(h)
bseq = seq1(get_residues(sub)[1])
print(f"B2 binder: {len(get_residues(sub)[0])} residues, {sub.array_length()} atoms -> {dst}")
print("   seq:", bseq)

# positive controls
for n in ("pd1_4zqk_B", "pd1_4zqk_B_full"):
    shutil.copy(f"{P5}/work/fsearch/target/{n}.pdb", f"{OUT}/CTRL__{n}.pdb")
print("staged positive controls: CTRL__pd1_4zqk_B.pdb, CTRL__pd1_4zqk_B_full.pdb")

# cross-check the B2 sequence against the one Job 7 recorded
import csv
csv.field_size_limit(10**7)
rec = [r for r in csv.DictReader(open(f"{P5}/work/job7/children_scored.csv"))
       if r["child_id"] == did]
assert len(rec) == 1
same = rec[0]["binder_seq"].strip().upper() == bseq
print(f"B2 sequence matches work/job7/children_scored.csv: {same} "
      f"({len(bseq)} aa)")
assert same
