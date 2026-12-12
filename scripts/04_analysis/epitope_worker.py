#!/usr/bin/env python
"""Epitope DISCOVERY score, on the AF3 PREDICTED (refolded) complex.

Phase 3 epitope = the 22 PD-L1 residues within 5.0 A (heavy atom) of PD-1 in 4ZQK.
For each design, the hotspot residues THAT CELL WAS GIVEN are excluded, and the score
is the fraction of the REMAINING epitope residues the binder contacts.

Contact cutoff 5.0 A, heavy atoms, min over atom pairs -- the SAME criterion that
defined the 22-residue epitope in Phase 3, so numerator and denominator are on one footing.
Target chain identified by SEQUENCE (the 6D length bug). Output numbering: auth = out + 17.

This is a RELEVANCE measure, not a quality filter. Denominators differ per cell
(nohot 22 / focused 19 / spread 15), so it is NOT comparable across guidance settings.
"""
import sys, csv, json
from multiprocessing import Pool
import numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure

EPITOPE_AUTH=[18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]
EPITOPE_OUT={a-17 for a in EPITOPE_AUTH}
TARGET_SEQ=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
            "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
     "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
     "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
HOT={"nohot":set(),
     "focused":{39,98,106},                      # auth 56/115/123
     "spread":{3,9,37,59,96,98,107}}             # auth 20/26/54/76/113/115/124
CUTOFF=5.0
def seq1(n): return "".join(AA3.get(str(x),"X") for x in n)

def one(arg):
    did,cell,guidance,cif=arg
    try:
        arr=get_structure(CIFFile.read(cif),model=1,use_author_fields=True)
        arr=arr[filter_amino_acids(arr)&(arr.element!="H")]
        chains=sorted(set(arr.chain_id)); seqs={}; nres={}
        for c in chains:
            ids,names=get_residues(arr[arr.chain_id==c]); nres[c]=len(ids); seqs[c]=seq1(names)
        tgt=[c for c in chains if seqs[c]==TARGET_SEQ]
        if not tgt:
            best=max(chains,key=lambda c: sum(a==b for a,b in zip(seqs[c],TARGET_SEQ)))
            tgt=[best] if nres[best]==115 else []
        bnd=[c for c in chains if c not in tgt]
        if not tgt or not bnd: return {"design_id":did,"err":"chain id failed"}
        t=arr[arr.chain_id==tgt[0]]; b=arr[arr.chain_id==bnd[0]]
        d=np.linalg.norm(t.coord[:,None,:]-b.coord[None,:,:],axis=-1)
        contact={int(r) for r in t.res_id[(d<=CUTOFF).any(axis=1)]}
        hs=HOT[guidance]
        rem=EPITOPE_OUT-hs                      # the residues NOT given as hotspots
        hit=len(contact&rem)
        return {"design_id":did,"cell":cell,"guidance":guidance,
                "n_remaining_epitope":len(rem),"n_discovered":hit,
                "discovery_fraction":round(hit/len(rem),6),
                "hotspots_given":len(hs),
                "hotspots_contacted":len(contact&hs),
                "n_target_contacts":len(contact),
                "target_seq_identical":int(seqs[tgt[0]]==TARGET_SEQ),"err":""}
    except Exception as e:
        return {"design_id":did,"err":repr(e)}

if __name__=="__main__":
    rows=list(csv.DictReader(open("runs/campaign/analysis/designs_long.csv")))
    jobs=[(r["design_id"],r["cell"],r["guidance"],r["refolded_structure_path"]) for r in rows]
    print(f"designs: {len(jobs)}   cutoff {CUTOFF} A heavy-atom")
    print("denominators:", {g:len(EPITOPE_OUT-HOT[g]) for g in HOT})
    with Pool(8) as p: res=p.map(one,jobs,chunksize=16)
    bad=[r for r in res if r.get("err")]; ok=[r for r in res if not r.get("err")]
    print(f"ok {len(ok)}  failed {len(bad)}")
    for r in bad[:5]: print("  FAIL",r["design_id"],r["err"])
    cols=["design_id","cell","guidance","n_remaining_epitope","n_discovered",
          "discovery_fraction","hotspots_given","hotspots_contacted",
          "n_target_contacts","target_seq_identical"]
    with open(sys.argv[1],"w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); w.writeheader()
        for r in sorted(ok,key=lambda x:x["design_id"]): w.writerow(r)
    print("wrote",sys.argv[1])
