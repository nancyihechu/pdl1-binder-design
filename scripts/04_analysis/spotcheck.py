#!/usr/bin/env python
"""Spot-check 5 designs: epitope count of 22 on the AF3 REFOLDED vs the DESIGNED CIF.
Same parser, same chain-by-sequence rule, same 5.0 A heavy-atom criterion as work/8d/epitope_worker.py.
5 chosen deterministically: evenly spaced in count_of_22 rank over the 1,981 (both ends included)."""
import csv, numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
ROOT="/path/to/PROJECT5"
EPITOPE_OUT={a-17 for a in [18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]}
TARGET_SEQ=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
            "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
     "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
     "TYR":"Y","VAL":"V"}
def count22(cif):
    arr=get_structure(CIFFile.read(cif),model=1,use_author_fields=True)
    arr=arr[filter_amino_acids(arr)&(arr.element!="H")]
    ch=sorted(set(arr.chain_id)); seqs={}; nres={}
    for c in ch:
        ids,names=get_residues(arr[arr.chain_id==c]); nres[c]=len(ids)
        seqs[c]="".join(AA3.get(str(x),"X") for x in names)
    tgt=[c for c in ch if seqs[c]==TARGET_SEQ]
    if not tgt:
        best=max(ch,key=lambda c: sum(a==b for a,b in zip(seqs[c],TARGET_SEQ)))
        tgt=[best] if nres[best]==115 else []
    bnd=[c for c in ch if c not in tgt]
    t=arr[arr.chain_id==tgt[0]]; b=arr[arr.chain_id==bnd[0]]
    d=np.linalg.norm(t.coord[:,None,:]-b.coord[None,:,:],axis=-1)
    contact={int(r) for r in t.res_id[(d<=5.0).any(axis=1)]}
    return len(contact&EPITOPE_OUT), len(contact), nres[bnd[0]], arr.array_length()
rows=sorted(csv.DictReader(open(f"{ROOT}/work/physics/master_bothpass.csv")),
            key=lambda r:(int(r["count_of_22"]),r["design_id"]))
idx=[round(i*(len(rows)-1)/4) for i in range(5)]
print(f"{'design_id':44} {'guid':8} {'refold':>7} {'design':>7} {'d':>4} | {'ncont_rf':>8} {'ncont_dz':>8} | {'Hrf':>5} {'Hdz':>5}")
ds=[]
for i in idx:
    r=rows[i]
    a=count22(r["refolded_path"]); b=count22(r["designed_path"])
    ds.append(a[0]-b[0])
    print(f"{r['design_id']:44} {r['guidance']:8} {a[0]:>7} {b[0]:>7} {a[0]-b[0]:>+4} | "
          f"{a[1]:>8} {b[1]:>8} | {a[3]:>5} {b[3]:>5}")
    assert a[0]==int(r["count_of_22"]), (r["design_id"],a[0],r["count_of_22"])
print(f"\nrefolded count reproduces epitope_counts.csv for all 5: yes")
print(f"refolded - designed, count of 22: {ds}  mean {np.mean(ds):+.1f}  max |d| {max(abs(x) for x in ds)}")
