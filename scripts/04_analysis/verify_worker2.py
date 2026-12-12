#!/usr/bin/env python
"""Prove physics_worker2 reproduces physics_worker exactly on CIF input (set A, 40 designs),
so the 'identical code and conventions' claim for the AF2/crystal rows is testable."""
import csv, sys, json
sys.path.insert(0, "/path/to/PROJECT5/work/physics")
import physics_worker2 as w2
ROOT = "/path/to/PROJECT5"
old = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/physics/physics_all1981.csv"))}
sets = [r for r in csv.DictReader(open(f"{ROOT}/work/physics/sets.csv")) if r["set"] == "A"]
pick = [sets[i] for i in range(0, len(sets), max(1, len(sets)//40))][:40]
cols = [c for c in next(iter(old.values())) if c != "design_id"]
nd = 0
for r in pick:
    new = w2.one((r["design_id"], r["measure_path"]))
    assert not new.get("err"), new
    o = old[r["design_id"]]
    for c in cols:
        if str(new[c]) != o[c]:
            print(f"  DIFF {r['design_id']} {c}: new={new[c]} old={o[c]}"); nd += 1
print(f"checked {len(pick)} designs x {len(cols)} columns; differences: {nd}")
assert nd == 0
print("physics_worker2 == physics_worker on CIF input: CONFIRMED")
