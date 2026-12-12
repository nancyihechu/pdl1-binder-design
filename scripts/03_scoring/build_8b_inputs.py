"""Write one single-sequence A3M + one precomputed features pickle per 8B design.

Target template feature is computed ONCE (the 115-residue PD-L1 chain and its
single-sequence a3m are identical in all 1,524 designs) and reused.
Binder always gets mk_mock_template -> template mask provably all zeros.
"""
import os, sys, json, shutil, pickle, numpy as np
from pathlib import Path
from colabfold.batch import (unserialize_msa, mk_template, mk_mock_template,
                             mk_hhsearch_db)

seqs_json, tmpl_cif, a3m_dir, pkl_dir = sys.argv[1:5]
seqs=json.load(open(seqs_json))
A=Path(a3m_dir); P=Path(pkl_dir)
for d in (A,P):
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
TD=P/"_tmpl"; TD.mkdir(); shutil.copy(tmpl_cif, TD); mk_hhsearch_db(str(TD))

def make_a3m(chains):
    L=[len(c) for c in chains]; tags=[str(101+i) for i in range(len(chains))]
    lines=["#"+",".join(map(str,L))+"\t"+",".join(["1"]*len(chains)),
           ">"+"\t".join(tags), "".join(chains)]
    for i,c in enumerate(chains):
        lines += [">"+tags[i], "-"*sum(L[:i])+c+"-"*sum(L[i+1:])]
    return "\n".join(lines)+"\n"

tgt_feat=None; n=0
for did,(tgt,bnd) in sorted(seqs.items()):
    txt=make_a3m([tgt,bnd])
    up,pa,uniq,card,_=unserialize_msa([txt], tgt+bnd)
    assert uniq==[tgt,bnd], did
    if tgt_feat is None:
        tgt_feat=mk_template(up[0], str(TD), tgt)
        dn=np.asarray(tgt_feat["template_domain_names"]).ravel()
        m=np.asarray(tgt_feat["template_all_atom_masks"])
        nres=int((m.sum(axis=-1)>0).any(axis=0).sum())
        print(f"target template computed once: domain "
              f"{[d.decode() if isinstance(d,bytes) else d for d in dn]} "
              f"templated {nres}/{len(tgt)} res  maskSum {m.sum():.0f}")
        assert len(dn)>0 and nres>=110, "target template inadequate"
    bfeat=mk_mock_template(bnd)
    assert float(np.asarray(bfeat["template_all_atom_masks"]).sum())==0.0, did
    (A/f"{did}.a3m").write_text(txt)
    with open(P/f"{did}.pickle","wb") as fh:
        pickle.dump((up,pa,uniq,card,[tgt_feat,bfeat]), fh)
    n+=1
shutil.rmtree(TD, ignore_errors=True)
print(f"wrote {n} a3m + {n} pickles; binder mask asserted 0 for all {n}")
