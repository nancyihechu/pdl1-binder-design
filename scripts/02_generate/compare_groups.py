#!/usr/bin/env python
"""Compare the group-1 (C_CRDGRP) and group-0 (C_CRD) runs.

Every number comes from files the pipeline wrote: the per_example_metrics.csv of each
run, plus the geometric free checks recomputed from each generated CIF.

Usage: python compare_groups.py <run_grp1> <run_grp0>
"""
import csv
import sys
from pathlib import Path

import numpy as np
from biotite.structure import filter_amino_acids, get_residues
from biotite.structure.io.pdbx import CIFFile, get_structure

# Phase 3 native PD-1 epitope, in OUTPUT numbering (target renumbered 1-115 => auth-17).
EPITOPE_AUTH = [18,19,20,23,26,54,56,58,63,66,76,113,115,117,119,120,121,122,123,124,125,126]
EPITOPE_OUT = {a - 17 for a in EPITOPE_AUTH}
HOTSPOTS_OUT = {39: "TYR", 98: "MET", 106: "TYR"}   # auth 56/115/123
TARGET_LEN = 115

METRICS = ["oracle_ppi.plddt_coi", "oracle_ppi.ipae_coi", "oracle_ppi.min_ipae_coi",
           "oracle_ppi.ptm_coi", "oracle_ppi.overall_plddt", "oracle_ppi.overall_iptm",
           "hotspot_obedience.hotspot_obedience", "refolded_backbone_rmsd.rmsd",
           "refolded_target_backbone_aligned_binder_rmsd.rmsd",
           "refolded_target_aligned_binder_rmsd.rmsd",
           "ppi.pass", "ppi.all_metrics_present", "pre_oracle_pass",
           "oracle_ppi.has_clash", "oracle_ppi.fraction_disordered"]


def geom(cif):
    """Free geometric checks: binder length, hotspot engagement, native-epitope overlap."""
    arr = get_structure(CIFFile.read(cif), model=1, use_author_fields=True)
    arr = arr[filter_amino_acids(arr) & (arr.element != "H")]
    chains = sorted(set(arr.chain_id))
    info = {c: len(get_residues(arr[arr.chain_id == c])[0]) for c in chains}
    tgt_c = [c for c in chains if info[c] == TARGET_LEN]
    bnd_c = [c for c in chains if info[c] != TARGET_LEN]
    if not tgt_c or not bnd_c:
        return None
    t, b = arr[arr.chain_id == tgt_c[0]], arr[arr.chain_id == bnd_c[0]]
    d = np.linalg.norm(t.coord[:, None, :] - b.coord[None, :, :], axis=-1)
    contact = {int(r) for r in t.res_id[(d <= 5.0).any(axis=1)]}
    hot_hit = sum(1 for r in HOTSPOTS_OUT if r in contact)
    return {"binder_len": info[bnd_c[0]],
            "hotspots_engaged": hot_hit,
            "epitope_overlap": len(contact & EPITOPE_OUT),
            "epitope_frac": len(contact & EPITOPE_OUT) / len(EPITOPE_OUT),
            "n_contact": len(contact)}


def load(run):
    run = Path(run)
    csvs = list(run.glob("inference_metrics/per_example_metrics.csv"))
    rows = []
    for c in csvs:
        rows += list(csv.DictReader(open(c)))
    out = []
    for r in rows:
        rec = {"example_id": r.get("example_id", ""), "seed": r.get("seed", "")}
        for m in METRICS:
            v = r.get(m, "")
            rec[m] = float(v) if v not in ("", "nan", None) else np.nan
        rec["_present"] = {m: (r.get(m, "") not in ("", None)) for m in METRICS}
        out.append(rec)
    for cif in sorted(run.glob("inference_samples/*/*_generated.cif")):
        g = geom(cif)
        key = cif.parent.name
        for rec in out:
            if rec["example_id"].startswith(key) or key.startswith(rec["example_id"]):
                if g:
                    rec.update(g)
    return out


def stat(rows, k):
    v = np.array([r.get(k, np.nan) for r in rows], dtype=float)
    v = v[np.isfinite(v)]
    return (len(v), v.mean(), v.std(), np.median(v), v.min(), v.max()) if len(v) else (0,)*6


a, b = load(sys.argv[1]), load(sys.argv[2])
print(f"group1 (C_CRDGRP) rows: {len(a)}   group0 (C_CRD) rows: {len(b)}")
print(f"seeds: grp1={sorted({r['seed'] for r in a})}  grp0={sorted({r['seed'] for r in b})}")

print("\n=== COLUMN PRESENCE (the 6A.2c question) ===")
for m in ["refolded_target_backbone_aligned_binder_rmsd.rmsd",
          "refolded_target_aligned_binder_rmsd.rmsd",
          "refolded_backbone_rmsd.rmsd", "ppi.pass", "ppi.all_metrics_present"]:
    pa = sum(r["_present"][m] for r in a); pb = sum(r["_present"][m] for r in b)
    print(f"  {m:55} grp1 {pa:2}/{len(a)}   grp0 {pb:2}/{len(b)}")

keys = METRICS + ["binder_len", "hotspots_engaged", "epitope_overlap", "epitope_frac", "n_contact"]
print(f"\n=== PER-METRIC COMPARISON (n, mean, sd, median) ===")
print(f"{'metric':<52}{'grp1 n':>7}{'mean':>9}{'sd':>8}{'med':>8} | {'grp0 n':>7}{'mean':>9}{'sd':>8}{'med':>8}")
for k in keys:
    sa, sb = stat(a, k), stat(b, k)
    if sa[0] == 0 and sb[0] == 0:
        print(f"{k:<52}{'ABSENT BOTH':>32} | {'':>32}")
        continue
    f = lambda s: (f"{s[0]:>7}{s[1]:>9.3f}{s[2]:>8.3f}{s[3]:>8.3f}" if s[0] else f"{0:>7}{'ABSENT':>25}")
    print(f"{k:<52}{f(sa)} | {f(sb)}")

print("\n=== ppi.pass BREAKDOWN (genuine fail needs pass=0 AND all_metrics_present=1) ===")
for name, rows in (("grp1", a), ("grp0", b)):
    npass = sum(1 for r in rows if r.get("ppi.pass") == 1.0)
    nind = sum(1 for r in rows if r.get("ppi.all_metrics_present") == 0.0)
    nfail = sum(1 for r in rows if r.get("ppi.pass") == 0.0 and r.get("ppi.all_metrics_present") == 1.0)
    print(f"  {name}: pass={npass}  genuine_fail={nfail}  indeterminate={nind}  of {len(rows)}")

print("\n=== USER FILTER ipae_coi < 10 ===")
for name, rows in (("grp1", a), ("grp0", b)):
    v = np.array([r.get("oracle_ppi.ipae_coi", np.nan) for r in rows], dtype=float)
    v = v[np.isfinite(v)]
    print(f"  {name}: {int((v < 10).sum())}/{len(v)} pass")
