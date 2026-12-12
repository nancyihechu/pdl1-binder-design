#!/usr/bin/env python
"""Binder-only backbone RMSD, done the way the repo intended but cannot emit under C_CRDGRP
group 1 (see 6A.2c): superimpose on the TARGET backbone, then measure the BINDER backbone only.

Also recomputes the whole-complex backbone RMSD with the repo's own convention
(align_mask = is_protein_backbone, i.e. superimpose on all protein backbone) as a self-check
against the pipeline's refolded_backbone_rmsd.rmsd.

Design and AF3 refold are atom-for-atom corresponding (verified: same chains, residue counts
and numbering), so no sequence alignment is needed.
"""
import sys, json
import numpy as np
from biotite.structure import filter_amino_acids, get_residues, superimpose, rmsd
from biotite.structure.io.pdbx import CIFFile, get_structure

AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
     "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
     "TYR":"Y","VAL":"V"}
TARGET_SEQ=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
            "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
BB=["N","CA","C","O"]

def load(p):
    a=get_structure(CIFFile.read(p),model=1,use_author_fields=True)
    return a[filter_amino_acids(a)&(a.element!="H")]

def seq1(names): return "".join(AA3.get(str(n),"X") for n in names)

def pair(design,refold):
    D,R=load(design),load(refold)
    if len(D)!=len(R):
        return {"ok":0,"why":f"atom count {len(D)} vs {len(R)}"}
    chains=sorted(set(D.chain_id))
    tgt=[c for c in chains if seq1(get_residues(D[D.chain_id==c])[1])==TARGET_SEQ]
    if not tgt: return {"ok":0,"why":"target chain not identified by sequence"}
    t=tgt[0]; bnd=[c for c in chains if c!=t]
    if not bnd: return {"ok":0,"why":"no binder chain"}
    b=bnd[0]
    mt=(D.chain_id==t)&np.isin(D.atom_name,BB)
    mb=(D.chain_id==b)&np.isin(D.atom_name,BB)
    mall=np.isin(D.atom_name,BB)
    out={"ok":1,"n_target_bb":int(mt.sum()),"n_binder_bb":int(mb.sum())}
    # 1) repo convention self-check: superimpose on ALL protein backbone, RMSD over same
    fit,_=superimpose(D[mall],R[mall])
    out["whole_complex_bb_rmsd"]=round(float(rmsd(D[mall],fit)),4)
    # 2) what we actually want: superimpose on TARGET backbone, measure BINDER backbone
    _,tf=superimpose(D[mt],R[mt])
    Rt=tf.apply(R)
    out["target_aligned_rmsd_of_target"]=round(float(rmsd(D[mt],Rt[mt])),4)
    out["binder_only_bb_rmsd"]=round(float(rmsd(D[mb],Rt[mb])),4)
    # 3) binder's own internal fold error, independent of docking: superimpose on binder itself
    fitb,_=superimpose(D[mb],R[mb])
    out["binder_selfaligned_bb_rmsd"]=round(float(rmsd(D[mb],fitb)),4)
    return out

if __name__=="__main__":
    tsv,outp=sys.argv[1],sys.argv[2]
    with open(tsv) as fh, open(outp,"w") as o:
        for line in fh:
            key,d,r=line.rstrip("\n").split("\t")
            try: rec=pair(d,r)
            except Exception as e: rec={"ok":0,"why":f"{type(e).__name__}: {e}"}
            rec["_key"]=key
            o.write(json.dumps(rec)+"\n"); o.flush()
