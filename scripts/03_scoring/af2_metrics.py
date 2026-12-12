"""Extract AF2 native metrics per design from ColabFold rank_001 output.

Literature filter (Watson et al. 2023, Nature 620:1089-1100, Extended Data Fig. 8F,
verbatim): "AF2 pLDDT of the monomer > 80, AF2 interaction pAE < 10,
AF2 r.m.s.d. monomer vs design < 1 A."
pae_interaction defined by Bennett et al. 2023 (Nat Commun 14:2625) as
"the average pAE of interchain residue pairs"; that paper's own RMSD leg is
af2_complex_rmsd < 5 A (Ca), reported here too.

RMSDs are Ca (Bennett specifies Ca). Target chain identified by SEQUENCE.
"""
import os, sys, json, glob, csv
from multiprocessing import Pool
import numpy as np, gemmi

TARGET=("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
        "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")

def aa(ch):
    return [r for r in ch if (i:=gemmi.find_tabulated_residue(r.name)) and i.is_amino_acid()]
def seq(res):
    return "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in res)
def ca(res):
    out=[]
    for r in res:
        d={a.name:a for a in r}
        if "CA" in d:
            p=d["CA"].pos; out.append([p.x,p.y,p.z])
    return np.array(out)
def kabsch_rmsd(P,Q):
    Pc,Qc=P-P.mean(0),Q-Q.mean(0)
    U,S,Vt=np.linalg.svd(Pc.T@Qc); d=np.sign(np.linalg.det(Vt.T@U.T))
    R=Vt.T@np.diag([1,1,d])@U.T
    return float(np.sqrt((((Pc@R.T)-Qc)**2).sum(1).mean())), R, P.mean(0), Q.mean(0)

def split(st):
    """-> (target_res, binder_res) by sequence, never by length."""
    m=st[0]; chains={ch.name:aa(ch) for ch in m}
    t=[c for c,r in chains.items() if seq(r)==TARGET]
    if len(t)!=1: raise ValueError(f"target by seq matched {len(t)}")
    b=[c for c in chains if c!=t[0]]
    if len(b)!=1: raise ValueError(f"{len(b)} non-target chains")
    return chains[t[0]], chains[b[0]]

def one(arg):
    did, pdb, scores, design_cif = arg
    try:
        st=gemmi.read_structure(pdb); st.setup_entities()
        pt,pb=split(st)
        ds=gemmi.read_structure(design_cif); ds.setup_entities()
        dt,db=split(ds)
        if len(pt)!=len(dt) or len(pb)!=len(db):
            raise ValueError(f"len mismatch pred({len(pt)},{len(pb)}) design({len(dt)},{len(db)})")
        j=json.load(open(scores))
        plddt=np.asarray(j["plddt"]); pae=np.asarray(j["pae"])
        nt,nb=len(pt),len(pb)
        if len(plddt)!=nt+nb: raise ValueError(f"plddt {len(plddt)} != {nt}+{nb}")
        # chain order in the a3m is target then binder; verify against the PDB order
        order=[ch.name for ch in st[0]]
        tgt_first = seq(aa(st[0][order[0]]))==TARGET
        ti,bi=(slice(0,nt),slice(nt,nt+nb)) if tgt_first else (slice(nb,nb+nt),slice(0,nb))
        # pae_interaction = mean pAE over interchain residue pairs (both blocks)
        inter=np.concatenate([pae[ti,bi].ravel(), pae[bi,ti].ravel()])
        Pt,Qt=ca(pt),ca(dt); Pb,Qb=ca(pb),ca(db)
        r_self,_,_,_ = kabsch_rmsd(Pb,Qb)                       # "monomer vs design"
        r_cplx,_,_,_ = kabsch_rmsd(np.vstack([Pt,Pb]),np.vstack([Qt,Qb]))
        _,R,pm,qm = kabsch_rmsd(Pt,Qt)                          # align on target...
        r_tgt=float(np.sqrt((((Pb-pm)@R.T+qm-Qb)**2).sum(1).mean()))   # ...measure binder
        return dict(design_id=did, af2_binder_plddt=float(plddt[bi].mean()),
                    af2_target_plddt=float(plddt[ti].mean()),
                    af2_overall_plddt=float(plddt.mean()),
                    af2_pae_interaction=float(inter.mean()),
                    af2_iptm=float(j["iptm"]), af2_ptm=float(j["ptm"]),
                    af2_binder_rmsd_self=r_self, af2_complex_rmsd=r_cplx,
                    af2_binder_rmsd_target_aligned=r_tgt,
                    binder_len=nb, err="")
    except Exception as e:
        return dict(design_id=did, err=repr(e))

def collect(run_dirs, want, paths):
    jobs=[]; miss=[]
    for did in sorted(want):
        hit=None
        for rd in run_dirs:
            p=glob.glob(f"{rd}/*{did}_unrelaxed_rank_001*.pdb")
            if p:
                s=glob.glob(f"{rd}/*{did}_scores_rank_001*.json")
                if s: hit=(p[0],s[0]); break
        if hit: jobs.append((did,hit[0],hit[1],paths[did]))
        else: miss.append(did)
    return jobs, miss

if __name__=="__main__":
    setjson, out_csv = sys.argv[1], sys.argv[2]
    run_dirs=sys.argv[3:]
    want=set(json.load(open(setjson)))
    paths={}
    with open("runs/campaign/analysis/designs_long.csv") as fh:
        for row in csv.DictReader(fh):
            if row["design_id"] in want: paths[row["design_id"]]=row["designed_structure_path"]
    jobs,miss=collect(run_dirs, want, paths)
    print(f"requested {len(want)}  found AF2 output {len(jobs)}  missing {len(miss)}")
    if miss: print("  e.g.", miss[:3])
    with Pool(8) as p: res=p.map(one, jobs, chunksize=8)
    bad=[r for r in res if r.get("err")]
    ok=[r for r in res if not r.get("err")]
    print(f"parsed {len(ok)}  failed {len(bad)}")
    for r in bad[:5]: print("  FAIL", r["design_id"], r["err"])
    cols=["design_id","binder_len","af2_binder_plddt","af2_target_plddt","af2_overall_plddt",
          "af2_pae_interaction","af2_iptm","af2_ptm","af2_binder_rmsd_self",
          "af2_complex_rmsd","af2_binder_rmsd_target_aligned"]
    with open(out_csv,"w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=cols,extrasaction="ignore"); w.writeheader()
        for r in sorted(ok,key=lambda x:x["design_id"]): w.writerow(r)
    print("wrote",out_csv,len(ok),"rows")
