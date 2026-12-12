#!/usr/bin/env python
"""Epitope coverage out of all 22 (hotspots INCLUDED) for every row of sets.csv, measured on
that set's own coordinate source -- the coordinate rule.  Identical criterion to 8D and to
Phase 10 Part A: 5.0 A heavy-atom minimum over atom pairs, the rule that DEFINED the 22.

Target renumbered 1-115 in both the AF3 refolded CIFs and the ColabFold model_1 PDBs, so
auth = out + 17 in both; asserted per structure by checking the target chain spans 1..115.
Recomputing sets A, B and D here is a free consistency check: they are AF3-measured, so the
values must equal work/export/epitope_counts.csv exactly.
"""
import sys, csv, json
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, "/path/to/PROJECT5/work/physics")
from physics_worker2 import load, AA3, TARGET_SEQ
from biotite.structure import get_residues

ROOT = "/path/to/PROJECT5"
EPITOPE_AUTH = [18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]
EPITOPE_OUT = {a - 17 for a in EPITOPE_AUTH}
HOT = {"nohot": set(), "focused": {39, 98, 106}, "spread": {3, 9, 37, 59, 96, 98, 107}}
CUTOFF = 5.0


def one(arg):
    key, path, guid = arg
    try:
        arr = load(path)
        chains = sorted(set(arr.chain_id)); seqs = {}; nres = {}
        for c in chains:
            ids, nm = get_residues(arr[arr.chain_id == c]); nres[c] = len(ids)
            seqs[c] = "".join(AA3.get(str(x), "X") for x in nm)
        tgt = [c for c in chains if seqs[c] == TARGET_SEQ]
        if not tgt:
            best = max(chains, key=lambda c: sum(a == b for a, b in zip(seqs[c], TARGET_SEQ)))
            tgt = [best] if nres[best] == 115 else []
        bnd = [c for c in chains if c not in tgt]
        if len(tgt) != 1 or len(bnd) != 1:
            return {"key": key, "err": f"chains {chains}"}
        t = arr[arr.chain_id == tgt[0]]; b = arr[arr.chain_id == bnd[0]]
        lo, hi = int(t.res_id.min()), int(t.res_id.max())
        if (lo, hi) != (1, 115):
            return {"key": key, "err": f"target numbering {lo}-{hi}, expected 1-115"}
        d = np.linalg.norm(t.coord[:, None, :] - b.coord[None, :, :], axis=-1)
        contact = {int(r) for r in t.res_id[(d <= CUTOFF).any(axis=1)]}
        hs = HOT[guid]
        return {"key": key, "err": "", "count_of_22": len(contact & EPITOPE_OUT),
                "nonhotspot_count": len(contact & (EPITOPE_OUT - hs)),
                "hotspots_contacted": len(contact & hs), "hotspots_given": len(hs),
                "n_target_contacts": len(contact)}
    except Exception as e:
        return {"key": key, "err": repr(e)}


if __name__ == "__main__":
    out_csv, ncpu = sys.argv[1], int(sys.argv[2])
    rows = list(csv.DictReader(open(f"{ROOT}/work/physics/sets.csv")))
    jobs = [(f'{r["set"]}|{r["design_id"]}', r["measure_path"], r["guidance"]) for r in rows]
    print(f"complexes {len(jobs)}  cutoff {CUTOFF} A", flush=True)
    with Pool(ncpu) as p:
        res = p.map(one, jobs, chunksize=16)
    bad = [r for r in res if r.get("err")]
    print(f"ok {len(res)-len(bad)}  failed {len(bad)}")
    for r in bad[:10]:
        print("  FAIL", r["key"], r["err"])
    with open(out_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["key", "err", "count_of_22", "nonhotspot_count",
                                           "hotspots_contacted", "hotspots_given",
                                           "n_target_contacts"], extrasaction="ignore")
        w.writeheader()
        for r in sorted(res, key=lambda x: x["key"]):
            w.writerow(r)
    print("wrote", out_csv)
    # consistency check against the 8D/Part A numbers for the AF3-measured sets
    ref = {r["design_id"]: r for r in csv.DictReader(open(f"{ROOT}/work/export/epitope_counts.csv"))}
    nd = nc = 0
    for r in res:
        s, did = r["key"].split("|", 1)
        if s in ("A", "B", "D") and not r.get("err") and did in ref:
            nc += 1
            if int(r["count_of_22"]) != int(ref[did]["count_of_22"]): nd += 1
    print(f"AF3-measured sets cross-checked against epitope_counts.csv: {nc} designs, {nd} differences")
