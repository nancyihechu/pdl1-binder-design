#!/usr/bin/env python
"""Define the five labelled sets and resolve, for each design:
  measure_path    the structure the physics/CMS/epitope panel is measured on
  measure_source  AF3_refolded | AF2_model1 | crystal
  design_path     the DESIGNED complex (for fold clustering, which this project has always
                  done on designed binder coordinates -- work/7c/extract_binder.py)

COORDINATE RULE (as instructed): each set is measured on the coordinates of a scorer that
ACCEPTED it.  A, B, D, E -> AF3 refolded.  C -> AF2 model_1 prediction.
Sets are kept SEPARATE and LABELLED; they are not merged and they overlap (notably
D intersects C: 55 % of AF3 near-misses pass the AF2 filter).
"""
import csv, json, glob, os, sys
ROOT = "/path/to/PROJECT5"

dl = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/runs/campaign/analysis/designs_long.csv"))}
epi = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/export/epitope_counts.csv"))}
assert len(dl) == len(epi) == 9900

# ---- AF2 model_1 pdb index, exactly as work/export/af2_extract.py builds it ----
af2pdb = {}
for rd in sorted(glob.glob(f"{ROOT}/runs/8b/shard*") + glob.glob(f"{ROOT}/runs/8c/shard*")):
    for p in glob.glob(f"{rd}/*_unrelaxed_rank_*_model_1_seed_*.pdb"):
        af2pdb[os.path.basename(p).split("_unrelaxed_rank_")[0]] = p
print(f"AF2 model_1 pdbs indexed: {len(af2pdb)}")

A = sorted(d for d in dl if epi[d]["af3_pass"] == "1" and epi[d]["af2_pass"] == "1")
B = sorted(d for d in dl if epi[d]["af3_pass"] == "1" and epi[d]["af2_pass"] == "0")
C = sorted(d for d in dl if epi[d]["af3_pass"] == "0" and epi[d]["af2_pass"] == "1")
D = sorted(r["design_id"] for r in csv.DictReader(open(f"{ROOT}/runs/campaign/analysis/near_misses_7c.csv")))
kids = list(csv.DictReader(open(f"{ROOT}/work/job1/children_af2.csv")))
E = sorted(r["child"] for r in kids if r["af2_pass"] == "1")
kid = {r["child"]: r for r in kids}
print(f"A={len(A)}  B={len(B)}  C={len(C)}  D={len(D)}  E={len(E)}")
for nm, s, exp in [("A", A, 1981), ("B", B, 797), ("C", C, 1909), ("D", D, 1028)]:
    assert len(s) == exp, (nm, len(s), exp)

rows = []
def add(sid, did, meas, src, design, cell, guid, L, parent=""):
    rows.append(dict(set=sid, design_id=did, measure_source=src, measure_path=meas,
                     design_path=design, cell=cell, guidance=guid, binder_length=L,
                     parent=parent))

for sid, ids in [("A", A), ("B", B), ("D", D)]:
    for d in ids:
        r = dl[d]
        add(sid, d, r["refolded_structure_path"], "AF3_refolded",
            r["designed_structure_path"], r["cell"], r["guidance"],
            int(float(r["binder_length"])))
miss_c = [d for d in C if d not in af2pdb]
for d in C:
    if d in af2pdb:
        r = dl[d]
        add("C", d, af2pdb[d], "AF2_model1", r["designed_structure_path"],
            r["cell"], r["guidance"], int(float(r["binder_length"])))
miss_e = []
for c in E:
    run, child = c.split("__", 1)
    base = f"{ROOT}/runs/pd/{run}/inference_samples/{child}"
    rf, dz = f"{base}/{child}_af3_ppi_refolded.cif", f"{base}/{child}_generated.cif"
    if not (os.path.exists(rf) and os.path.exists(dz)):
        miss_e.append(c); continue
    p = kid[c]["parent"]; r = dl[p]
    add("E", c, rf, "AF3_refolded", dz, r["cell"], r["guidance"],
        int(float(kid[c]["binder_length"])), parent=p)
print(f"missing AF2 pdb in C: {len(miss_c)}   missing child files in E: {len(miss_e)}")
assert not miss_c and not miss_e, (miss_c[:3], miss_e[:3])

out = f"{ROOT}/work/physics/sets.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("wrote", out, len(rows), "rows")
for sid in "ABCDE":
    n = sum(1 for r in rows if r["set"] == sid)
    print(f"  set {sid}: {n:5d}  source {next(r['measure_source'] for r in rows if r['set']==sid)}")
# overlaps, stated rather than hidden
S = {sid: {r["design_id"] for r in rows if r["set"] == sid} for sid in "ABCD"}
print("\noverlaps among A-D (E is children, disjoint by construction):")
for x in "ABCD":
    print("  " + "  ".join(f"{x}n{y}={len(S[x]&S[y])}" for y in "ABCD"))
