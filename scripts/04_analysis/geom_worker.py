#!/usr/bin/env python
"""Free geometric checks for one generated CIF. Phase 3 contact method, unchanged:
all heavy atoms of the target chain vs all heavy atoms of the binder chain, 5.0 A cutoff.
Target is identified by length (115 residues, from inputs/4zqk_pdl1_chainA.cif);
output numbering renumbers each chain from 1, so auth = out + 17.
"""
import sys, json
import numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure

EPITOPE_AUTH = [18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]
EPITOPE_OUT  = {a - 17 for a in EPITOPE_AUTH}
TARGET_LEN   = 115
# PD-L1 chain A sequence from inputs/4zqk_pdl1_chainA.cif (Phase 3, auth 18-132).
# Identifying the target by SEQUENCE not length: the 96-120 bin spans 115, so a
# length test silently fails whenever the binder is itself 115 residues (159 designs).
TARGET_SEQ = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSS"
              "YRQRARLLKDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

def seq1(names):
    return "".join(AA3.get(str(n), "X") for n in names)
# hotspot residues per guidance setting, in OUTPUT numbering (auth - 17)
HOT = {
    "nohot":   {},
    "focused": {39: "TYR", 98: "MET", 106: "TYR"},                       # auth 56/115/123
    "spread":  {3: "THR", 9: "ASP", 37: "ILE", 59: "VAL",
                96: "ARG", 98: "MET", 107: "LYS"},                       # auth 20/26/54/76/113/115/124
}

def geom(cif, guidance):
    arr = get_structure(CIFFile.read(cif), model=1, use_author_fields=True)
    arr = arr[filter_amino_acids(arr) & (arr.element != "H")]
    chains = sorted(set(arr.chain_id))
    nres, seqs = {}, {}
    for c in chains:
        ids, names = get_residues(arr[arr.chain_id == c])
        nres[c] = len(ids); seqs[c] = seq1(names)
    tgt = [c for c in chains if seqs[c] == TARGET_SEQ]
    if not tgt:                                  # fall back to best match, then report it
        best = max(chains, key=lambda c: sum(a == b for a, b in zip(seqs[c], TARGET_SEQ)))
        tgt = [best] if nres[best] == TARGET_LEN else []
    bnd = [c for c in chains if c not in tgt]
    if not tgt or not bnd:
        return {"geom_ok": 0, "chains": ",".join(f"{c}:{nres[c]}" for c in chains)}
    t, b = arr[arr.chain_id == tgt[0]], arr[arr.chain_id == bnd[0]]
    d = np.linalg.norm(t.coord[:, None, :] - b.coord[None, :, :], axis=-1)
    close = d <= 5.0
    contact = {int(r) for r in t.res_id[close.any(axis=1)]}
    hs = HOT[guidance]
    rec = {"geom_ok": 1,
           "binder_length": int(nres[bnd[0]]),
           "n_target_contacts": len(contact),
           "epitope_residues_contacted": len(contact & EPITOPE_OUT),
           "epitope_fraction": round(len(contact & EPITOPE_OUT) / len(EPITOPE_OUT), 6),
           "n_hotspots": len(hs),
           "hotspots_engaged": sum(1 for r in hs if r in contact),
           "target_seq_identical": int(seqs[tgt[0]] == TARGET_SEQ),
           "target_chain": tgt[0], "binder_chain": bnd[0]}
    rec["hotspot_fraction_engaged"] = round(rec["hotspots_engaged"]/len(hs), 6) if hs else ""
    # min distance binder -> each hotspot residue, and identity check
    mind, ident_ok = [], 1
    for r, aa in sorted(hs.items()):
        m = t.res_id == r
        if not m.any():
            ident_ok = 0; continue
        if t.res_name[m][0] != aa: ident_ok = 0
        mind.append(float(d[m].min()))
    rec["min_hotspot_dist"] = round(min(mind), 4) if mind else ""
    rec["max_hotspot_dist"] = round(max(mind), 4) if mind else ""
    rec["hotspot_identities_ok"] = ident_ok if hs else ""
    rec["target_len_ok"] = int(nres[tgt[0]] == TARGET_LEN)
    return rec

if __name__ == "__main__":
    cif, guidance, key = sys.argv[1], sys.argv[2], sys.argv[3]
    try:
        r = geom(cif, guidance)
    except Exception as e:
        r = {"geom_ok": 0, "geom_error": f"{type(e).__name__}: {e}"}
    r["_key"] = key
    print(json.dumps(r))
