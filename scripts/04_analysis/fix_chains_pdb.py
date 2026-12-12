"""Rewrite as REAL PDB every work/7c/chains_pdb/*.pdb whose content is actually mmCIF.

Root cause of the bug being fixed: work/7c/extract_binder.py writes with
    f = CIFFile(); set_structure(f, arr); f.write(dst)
i.e. mmCIF content regardless of the destination name. The 3,833 files written in 7C went
through a PDB writer; the 6,067 added when the set was extended to all 9,900 reused this
CIF writer with a .pdb destination. foldseek createdb then ingested only the 3,833 and
reported "Ignore N out of M" rather than failing, which surfaced downstream as the
"Foldseek output mismatch" RuntimeError.
"""
import sys, os, csv
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile
from multiprocessing import Pool

AA3={"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H",
     "ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W",
     "TYR":"Y","VAL":"V"}
TARGET_SEQ=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
            "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
def seq1(n): return "".join(AA3.get(str(x),"X") for x in n)

def one(job):
    did, src, dst = job
    try:
        a=get_structure(CIFFile.read(src),model=1,use_author_fields=True)
        a=a[filter_amino_acids(a)&(a.element!="H")]
        chains=sorted(set(a.chain_id))
        tgt=[c for c in chains if seq1(get_residues(a[a.chain_id==c])[1])==TARGET_SEQ]
        bnd=[c for c in chains if c not in tgt]
        if len(tgt)!=1 or len(bnd)!=1: return (did,f"tgt={tgt} bnd={bnd}")
        f=PDBFile(); f.set_structure(a[a.chain_id==bnd[0]]); f.write(dst)
        with open(dst) as fh: h=fh.read(5)
        if not (h.startswith("ATOM") or h.startswith("CRYST") or h.startswith("HEADE")):
            return (did,f"still not PDB: {h!r}")
        return (did,"")
    except Exception as e:
        return (did,f"{type(e).__name__}: {e}")

if __name__=="__main__":
    paths={}
    for r in csv.DictReader(open("runs/campaign/analysis/designs_long.csv")):
        paths[r["design_id"]]=(r["cell"], r["designed_structure_path"])
    jobs=[]
    for d,(cl,src) in paths.items():
        dst=f"work/7c/chains_pdb/{cl}__{d}.pdb"
        if not os.path.exists(dst): jobs.append((d,src,dst)); continue
        with open(dst) as fh:
            if fh.read(5).startswith("data_"): jobs.append((d,src,dst))
    print(f"files to rewrite as real PDB: {len(jobs)}", flush=True)
    with Pool(8) as p: res=p.map(one, jobs, chunksize=32)
    bad=[r for r in res if r[1]]
    print(f"rewritten ok {len(res)-len(bad)}   failed {len(bad)}")
    for r in bad[:5]: print("  FAIL",r[0],r[1])
