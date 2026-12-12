#!/usr/bin/env python
"""Phase 14 step 1: the 1,981 both-pass binder sequences as a FASTA, with their fold ids.

Read from work/physics/bothpass_physics.csv, the Phase 10 deliverable -- the same 1,981
designs and the same `fold_id` (the pooled both-pass foldseek clustering, 193 folds).
Nothing is recomputed.
"""
import csv, json
from collections import Counter
P5 = "/path/to/PROJECT5"
R = list(csv.DictReader(open(f"{P5}/work/physics/bothpass_physics.csv")))
assert len(R) == 1981, len(R)
folds = {r["design_id"]: int(r["fold_id"]) for r in R}
assert len(set(folds.values())) == 193, len(set(folds.values()))

seqs = {}
for r in R:
    s = r["binder_seq"].strip().upper()
    assert s and set(s) <= set("ACDEFGHIKLMNPQRSTVWY"), r["design_id"]
    assert len(s) == int(r["binder_length"]), r["design_id"]
    seqs[r["design_id"]] = s

L = [len(s) for s in seqs.values()]
print(f"sequences            : {len(seqs)}")
print(f"length               : min {min(L)}  median {sorted(L)[len(L)//2]}  max {max(L)}")
print(f"identical duplicates : {len(seqs) - len(set(seqs.values()))} "
      f"({len(set(seqs.values()))} distinct strings)")
dup = Counter(seqs.values())
print(f"largest identical group: {max(dup.values())}")
print(f"folds                : {len(set(folds.values()))}")

p = f"{P5}/work/seqdiv/bothpass_binders.fasta"
with open(p, "w") as f:
    for d, s in seqs.items():
        f.write(f">{d}\n{s}\n")
json.dump(folds, open(f"{P5}/work/seqdiv/folds.json", "w"))
import os
print(f"\nwrote {p}  ({os.path.getsize(p)} bytes)")
