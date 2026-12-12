#!/usr/bin/env python
"""Build the foldseek clustering spec: one clustering per set, plus ONE clustering of the
union of all distinct designs.

Why the union run is needed: cluster ids from separate easy-cluster runs are not comparable
with each other, and easy-cluster's greedy set-cover makes counts non-monotone under
filtering (8C-pre: 2,682->2,706 designs went 288->269 folds).  So "private to this set vs
already in A's 193" can only be answered inside ONE common frame.

Binder chains are DESIGNED coordinates: work/7c/chains_pdb for the 9,900 campaign designs
(rewritten as real PDB by work/export/fix_chains_pdb.py) and work/physics/chains_E for the
932 children.
"""
import csv, json, os
ROOT = "/path/to/PROJECT5"
rows = list(csv.DictReader(open(f"{ROOT}/work/physics/sets.csv")))

def path(r):
    if r["set"] == "E":
        return f"{ROOT}/work/physics/chains_E/{r['design_id']}.pdb"
    return f"{ROOT}/work/7c/chains_pdb/{r['cell']}__{r['design_id']}.pdb"

spec, seen = {}, {}
for sid in "ABCDE":
    ps = []
    for r in rows:
        if r["set"] != sid:
            continue
        p = path(r)
        assert os.path.exists(p), p
        ps.append(p); seen[p] = r["set"]
    spec[f"set{sid}"] = sorted(ps)
    print(f"set{sid}: {len(ps)} chains")
spec["UNION"] = sorted(seen)
print(f"UNION: {len(spec['UNION'])} distinct designs "
      f"(A+B+C+D+E = {sum(len(spec['set'+s]) for s in 'ABCDE')}, "
      f"minus the C/D overlap)")
json.dump(spec, open(f"{ROOT}/work/physics/_cluster_spec.json", "w"))
print("wrote work/physics/_cluster_spec.json")
