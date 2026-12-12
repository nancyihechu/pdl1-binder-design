#!/usr/bin/env python
"""Write the Modeller template PDB from 4ZQK: chains A (PD-L1) and B (PD-1),
amino acids only, heavy atoms only, author numbering preserved.  Also emit the
PIR alignment that tells Modeller what to build.

TARGET definition, and what is deliberately NOT built:
  chain A = auth 18-132, all 115 residues (SEQRES for entity 1 is exactly this range,
            so PD-L1 has NO missing residues -- only 13 incomplete side chains).
  chain B = auth 33-146, 114 residues.  The crystal resolves 106 of them; the internal
            loop auth 85-92 (8 residues) is unmodelled and IS built.
            SEQRES for entity 2 runs to auth 150, so auth 147-150 are also unresolved --
            these are a DISORDERED C-TERMINAL TAIL and are NOT built, because extending
            a disordered terminus adds a flapping 4-residue tail with no structural
            basis and nothing to restrain it.
"""
import numpy as np
from biotite.structure.io.pdbx import CIFFile, get_structure
from biotite.structure.io.pdb import PDBFile
from biotite.structure import filter_amino_acids, get_residue_starts

ROOT = "/path/to/PROJECT5"
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
RANGE = {"A": (18, 132), "B": (33, 146)}

f = CIFFile.read(f"{ROOT}/downloads/4zqk/4zqk.cif")
arr = get_structure(f, model=1, use_author_fields=True)
arr = arr[filter_amino_acids(arr) & (arr.element != "H")]
arr = arr[np.isin(arr.chain_id, ["A", "B"])]

# SEQRES per entity, and the auth offset of SEQRES position 1
ep = f.block["entity_poly"]
seqres = {str(e): "".join(s.split()) for e, s in
          zip(ep["entity_id"].as_array(), ep["pdbx_seq_one_letter_code_can"].as_array())}
ENT = {"A": "1", "B": "2"}
OFF = {"A": 18, "B": 33}        # auth id of SEQRES position 1, from pdbx_poly_seq_scheme

tgt, tpl = {}, {}
for ch in ("A", "B"):
    lo, hi = RANGE[ch]
    s = arr[arr.chain_id == ch]
    st = get_residue_starts(s, add_exclusive_stop=True)
    present = {int(s.res_id[st[k]]): str(s.res_name[st[k]]) for k in range(len(st) - 1)}
    sq = seqres[ENT[ch]]
    t_chars, p_chars = [], []
    for rid in range(lo, hi + 1):
        want = sq[rid - OFF[ch]]
        t_chars.append(want)
        if rid in present:
            got = AA3[present[rid]]
            assert got == want, f"chain {ch} auth {rid}: structure {got} vs SEQRES {want}"
            p_chars.append(got)
        else:
            p_chars.append("-")
    tgt[ch] = "".join(t_chars); tpl[ch] = "".join(p_chars)
    print(f"chain {ch}: target {len(tgt[ch])} residues auth {lo}-{hi}; "
          f"template resolved {len(tpl[ch]) - tpl[ch].count('-')}, to build {tpl[ch].count('-')}")

PDBFile().set_structure(arr) if False else None
pf = PDBFile(); pf.set_structure(arr); pf.write(f"{ROOT}/work/md/prep/4zqk_tpl.pdb")
print("wrote work/md/prep/4zqk_tpl.pdb", arr.array_length(), "heavy atoms")

ali = (f">P1;4zqk_tpl\nstructureX:4zqk_tpl:{RANGE['A'][0]}:A:{RANGE['B'][1]}:B::::\n"
       f"{tpl['A']}/{tpl['B']}*\n\n"
       f">P1;4zqk_full\nsequence:4zqk_full:.:.:.:.::::\n"
       f"{tgt['A']}/{tgt['B']}*\n")
open(f"{ROOT}/work/md/prep/4zqk.ali", "w").write(ali)
print("wrote work/md/prep/4zqk.ali")
