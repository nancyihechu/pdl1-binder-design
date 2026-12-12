"""design_id -> (target_seq, binder_seq) for the 8B set, read from the designed CIFs.
Target chain identified by SEQUENCE, never by length (the 6D bug)."""
import json, csv, sys
from multiprocessing import Pool
import gemmi

TARGET=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
        "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")

def seq_of(chain):
    s=[]
    for r in chain:
        i=gemmi.find_tabulated_residue(r.name)
        if i and i.is_amino_acid(): s.append(i.one_letter_code.upper())
    return "".join(s)

def one(arg):
    did,path=arg
    try:
        st=gemmi.read_structure(path); st.setup_entities()
        seqs={ch.name:seq_of(ch) for ch in st[0]}
        tgt=[c for c,s in seqs.items() if s==TARGET]
        if len(tgt)!=1: return (did,None,f"target by seq matched {len(tgt)} chains")
        bnd=[c for c in seqs if c!=tgt[0]]
        if len(bnd)!=1: return (did,None,f"{len(bnd)} non-target chains")
        return (did,(seqs[tgt[0]],seqs[bnd[0]]),None)
    except Exception as e:
        return (did,None,repr(e))

if __name__=="__main__":
    want=set(json.load(open(sys.argv[1])))
    paths={}
    with open("runs/campaign/analysis/designs_long.csv") as fh:
        for row in csv.DictReader(fh):
            if row["design_id"] in want: paths[row["design_id"]]=row["designed_structure_path"]
    missing=want-set(paths)
    print(f"requested {len(want)}  resolved paths {len(paths)}  missing {len(missing)}")
    if missing: print("  e.g.",list(missing)[:3])
    with Pool(8) as p: res=p.map(one, sorted(paths.items()), chunksize=16)
    ok={d:v for d,v,e in res if v}; bad=[(d,e) for d,v,e in res if not v]
    print(f"extracted {len(ok)}  failed {len(bad)}")
    for d,e in bad[:5]: print("  FAIL",d,e)
    assert all(v[0]==TARGET for v in ok.values()), "target seq mismatch"
    L=sorted(len(v[1]) for v in ok.values())
    print(f"binder lengths: min {L[0]}  max {L[-1]}  n {len(L)}")
    json.dump({d:list(v) for d,v in ok.items()}, open(sys.argv[2],"w"))
    print("wrote",sys.argv[2])
