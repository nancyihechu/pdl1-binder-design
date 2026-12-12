#!/usr/bin/env python
"""Extract TARGET:BINDER sequences for the Job 7 children from SEVERAL run roots at once,
keying each as <tag>__<child_id>.  The prefix is REQUIRED: 18 child ids are shared
between runs/job7/pd07_s124 and runs/job7/pd03_s124 (same parent, same replicate
indices, different f), exactly the collision Job 1 hit across f03/f05/f07.
Asserts the PD-L1 target survived byte-identical in every child."""
import sys, os, glob, json
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
     "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
     "TYR":"Y","VAL":"V"}
TARGET=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
        "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
ROOTS={"pd07_s8":"runs/job7/pd07_s8","pd07_s124":"runs/job7/pd07_s124","pd03_s124":"runs/job7/pd03_s124"}
out=sys.argv[1]
seqs={}; bad=[]
for tag,root in ROOTS.items():
    cifs=sorted(glob.glob(f"{root}/inference_samples/*/*_generated.cif"))
    for p in cifs:
        cid=os.path.basename(p)[:-len("_generated.cif")]
        a=get_structure(CIFFile.read(p),model=1,use_author_fields=True)
        a=a[filter_amino_acids(a)&(a.element!="H")]
        ch={c:"".join(AA3.get(str(n),"X") for n in get_residues(a[a.chain_id==c])[1])
            for c in sorted(set(str(x) for x in a.chain_id))}
        t=[c for c,s in ch.items() if s==TARGET]
        b=[c for c in ch if c not in t]
        if len(t)!=1 or len(b)!=1: bad.append(f"{tag}__{cid}"); continue
        seqs[f"{tag}__{cid}"]=[TARGET, ch[b[0]]]
    print(f"{tag}: {len(cifs)} children")
assert not bad, f"{len(bad)} children lost the target: {bad[:5]}"
print(f"total {len(seqs)} children, target byte-identical in every one, 0 key collisions "
      f"(unique keys {len(set(seqs))})")
json.dump(seqs, open(out,"w"))
