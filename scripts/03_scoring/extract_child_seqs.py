#!/usr/bin/env python
"""Pull TARGET:BINDER sequences out of every child CIF under a run root.
Asserts the PD-L1 target sequence came through byte-identical in every child,
as in work/job1/extract_child_seqs.py."""
import sys, os, glob, json
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
     "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
     "TYR":"Y","VAL":"V"}
TARGET=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
        "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
root, out = sys.argv[1], sys.argv[2]
cifs = sorted(glob.glob(f"{root}/inference_samples/*/*_generated.cif"))
print(f"child CIFs found: {len(cifs)}")
seqs={}; bad=[]
for p in cifs:
    jid=os.path.basename(p)[:-len("_generated.cif")]
    a=get_structure(CIFFile.read(p),model=1,use_author_fields=True)
    a=a[filter_amino_acids(a)&(a.element!="H")]
    chains={}
    for c in sorted(set(a.chain_id)):
        chains[c]="".join(AA3.get(str(n),"X") for n in get_residues(a[a.chain_id==c])[1])
    t=[c for c,s in chains.items() if s==TARGET]
    if not t: bad.append(jid); continue
    b=[c for c in chains if c!=t[0]]
    if not b: bad.append(jid); continue
    seqs[jid]=[TARGET, chains[b[0]]]
assert not bad, f"{len(bad)} children lost the target sequence: {bad[:5]}"
print(f"ok: {len(seqs)} children, target byte-identical in every one")
json.dump(seqs, open(out,"w"))
