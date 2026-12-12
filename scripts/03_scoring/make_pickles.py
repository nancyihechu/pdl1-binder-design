"""Precompute ColabFold MSA+template features per design.

Templates the TARGET chain only (chain 0) from a PD-L1-only mmCIF; the BINDER
chain gets an explicit mk_mock_template (all-zero mask), because ColabFold's
--custom-template-path applies to every chain and hhsearch returns 8-10 residue
junk hits on the binder. Writes <out>/<jobname>.pickle, which batch.py loads
instead of calling get_msa_and_templates -- so nothing is computed at run time
and no network call is possible.
"""
import os, sys, shutil, pickle, numpy as np
from pathlib import Path
from colabfold.batch import (get_queries, unserialize_msa, mk_template,
                             mk_mock_template, mk_hhsearch_db)

a3m_dir, tmpl_cif, out_dir = sys.argv[1], sys.argv[2], sys.argv[3]
work = Path(out_dir); work.mkdir(parents=True, exist_ok=True)
TD = work / "_tmpl"; shutil.rmtree(TD, ignore_errors=True); TD.mkdir()
shutil.copy(tmpl_cif, TD); mk_hhsearch_db(str(TD))

q, is_complex = get_queries(Path(a3m_dir))
assert is_complex, "expected 2-chain complexes"
print(f"{'design':44}{'chain':8}{'tmplRes':>9}{'maskSum':>10}  domain")
print("-"*80)
n=0
for jobname, qs, a3m in q:
    up, pa, uniq, card, _ = unserialize_msa(a3m, qs)
    assert len(uniq)==2, f"{jobname}: {len(uniq)} chains"
    tf=[]
    for i, seq in enumerate(uniq):
        if i == 0:
            feat = mk_template(up[i], str(TD), seq)          # real template, local hhsearch
            dn = np.asarray(feat["template_domain_names"]).ravel()
            assert len(dn) > 0, f"{jobname}: target got no template"
        else:
            feat = mk_mock_template(seq)                      # binder: provably all zeros
        tf.append(feat)
        m = np.asarray(feat["template_all_atom_masks"])
        nres = int((m.sum(axis=-1) > 0).any(axis=0).sum()) if m.size else 0
        nm = [d.decode() if isinstance(d, bytes) else str(d)
              for d in np.asarray(feat["template_domain_names"]).ravel()]
        print(f"{jobname[:44]:44}{'TARGET' if i==0 else 'BINDER':8}{nres:>9}{float(m.sum()):>10.0f}  {nm[:1]}")
        if i == 1:
            assert float(m.sum()) == 0.0, f"{jobname}: binder mask not zero"
    with open(work / f"{jobname}.pickle", "wb") as fh:
        pickle.dump((up, pa, uniq, card, tf), fh)
    n += 1
shutil.rmtree(TD, ignore_errors=True)
print("-"*80)
print(f"wrote {n} pickles to {work}; binder mask asserted == 0 for every design")
