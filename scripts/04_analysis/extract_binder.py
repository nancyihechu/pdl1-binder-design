#!/usr/bin/env python
"""Write binder-only (chain-of-interest) single-chain CIFs, which the campaign did not save
because it ran with --no-foldseek (save_chain_of_interest defaults false).

The repo's diversity_foldseek() requires single-chain inputs; this produces them from the
DESIGNED complex, which is what the repo clusters (designed_chain_path), not the refold.
Target chain is identified by SEQUENCE (see the 6D bug: a length test fails when the binder
is itself 115 residues).
"""
import sys, os
import numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure, set_structure

AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
     "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
     "TYR":"Y","VAL":"V"}
TARGET_SEQ=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
            "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
def seq1(n): return "".join(AA3.get(str(x),"X") for x in n)

def run(tsv):
    n_ok=n_bad=0
    for line in open(tsv):
        did,src,dst=line.rstrip("\n").split("\t")
        if os.path.exists(dst): n_ok+=1; continue
        try:
            a=get_structure(CIFFile.read(src),model=1,use_author_fields=True)
            a=a[filter_amino_acids(a)&(a.element!="H")]
            chains=sorted(set(a.chain_id))
            tgt=[c for c in chains if seq1(get_residues(a[a.chain_id==c])[1])==TARGET_SEQ]
            bnd=[c for c in chains if c not in tgt]
            if len(tgt)!=1 or len(bnd)!=1:
                print(f"SKIP {did}: tgt={tgt} bnd={bnd}",file=sys.stderr); n_bad+=1; continue
            f=CIFFile(); set_structure(f,a[a.chain_id==bnd[0]]); f.write(dst); n_ok+=1
        except Exception as e:
            print(f"FAIL {did}: {type(e).__name__}: {e}",file=sys.stderr); n_bad+=1
    print(f"{tsv}: ok={n_ok} bad={n_bad}")
if __name__=="__main__": run(sys.argv[1])
