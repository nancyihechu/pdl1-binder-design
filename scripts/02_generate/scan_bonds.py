#!/usr/bin/env python
"""Scan staged CIFs for the peptide-bond stretch that trips atomworks'
ValidateBatchInvariants (polymerization limit 2.0 A on C(i)--N(i+1)).
Reproduces the validator's own check so a resubmit does not simply hit the next bad file.
"""
import sys, glob, os, json
import numpy as np
from biotite.structure import filter_amino_acids
from biotite.structure.io.pdbx import CIFFile, get_structure
LIMIT = 2.0
bad = {}
files = sorted(glob.glob(sys.argv[1]))
for p in files:
    a = get_structure(CIFFile.read(p), model=1, use_author_fields=True)
    a = a[filter_amino_acids(a) & (a.element != "H")]
    worst = 0.0; where = None
    for ch in sorted(set(a.chain_id)):
        s = a[a.chain_id == ch]
        C = s[s.atom_name == "C"]; N = s[s.atom_name == "N"]
        ci = {int(r): x for r, x in zip(C.res_id, C.coord)}
        ni = {int(r): x for r, x in zip(N.res_id, N.coord)}
        for r in sorted(ci):
            if r+1 in ni:
                d = float(np.linalg.norm(ci[r] - ni[r+1]))
                if d > worst: worst, where = d, f"{ch}:{r}C--{r+1}N"
    if worst > LIMIT:
        bad[os.path.basename(p)[:-4]] = {"max_bond": round(worst, 3), "where": where}
print(f"scanned {len(files)} files; {len(bad)} exceed {LIMIT} A")
for k, v in sorted(bad.items(), key=lambda x: -x[1]["max_bond"]):
    print(f"  {k}  {v['max_bond']} A  at {v['where']}")
json.dump(bad, open(sys.argv[2], "w"), indent=1)
