#!/usr/bin/env python
"""PHASE 6D. Builds, from files the pipeline wrote and nothing else:
  1. runs/campaign/analysis/designs_long.csv  - one row per design (9900)
  2. the funnel table per cell
  3. pass / near-miss / fail flags
  4. the length x guidance interaction test
Every value traces to per_example_metrics.csv or to a generated CIF.
"""
import csv, json, glob, os, sys
import numpy as np
from scipy import stats
from scipy.optimize import minimize

ROOT = "/path/to/PROJECT5"
BINS = ["50_70", "71_95", "96_120"]
GUID = ["nohot", "focused", "spread"]
CELLS = [f"{b}_{g}" for b in BINS for g in GUID]

# ---- the user's filter (their decision, Phase 6B) -------------------------------
CRIT = [("min_ipae_coi",  "oracle_ppi.min_ipae_coi",       "max", 1.5),
        ("ptm_coi",       "oracle_ppi.ptm_coi",            "min", 80.0),
        ("rmsd",          "refolded_backbone_rmsd.rmsd",   "max", 2.5)]

AF3 = ["oracle_ppi.overall_plddt","oracle_ppi.overall_pae","oracle_ppi.overall_ptm",
       "oracle_ppi.overall_iptm","oracle_ppi.ranking_score","oracle_ppi.fraction_disordered",
       "oracle_ppi.has_clash","oracle_ppi.min_ipae_A_1_B_1","oracle_ppi.iptm_A_1_B_1",
       "oracle_ppi.plddt_coi","oracle_ppi.ptm_coi","oracle_ppi.pae_coi","oracle_ppi.ipae_coi",
       "oracle_ppi.min_ipae_coi","oracle_ppi.iptm_coi","refolded_backbone_rmsd.rmsd"]
PREFILT = ["pre_oracle_pass",
           "amino_acid_composition.n_generated_unknown_residues",
           "sequence_adherence.n_violations",
           "sequence_probability_adherence.n_zero_violations",
           "sequence_probability_adherence.n_one_violations"]
REPO = ["ppi.pass","ppi.all_metrics_present"]
INLINE = ["hotspot_obedience.hotspot_obedience","amino_acid_composition.n_standard_residues",
          "amino_acid_composition.ala_fraction","amino_acid_composition.val_fraction",
          "amino_acid_composition.gly_fraction"]
GEOMK = ["binder_length","n_target_contacts","epitope_residues_contacted","epitope_fraction",
         "n_hotspots","hotspots_engaged","hotspot_fraction_engaged","min_hotspot_dist",
         "max_hotspot_dist","hotspot_identities_ok","target_len_ok","geom_ok"]

def fnum(v):
    if v is None: return np.nan
    v = str(v).strip()
    if v in ("", "nan", "None"): return np.nan
    try: return float(v)
    except ValueError: return np.nan

# ---------------- load metrics + geometry ---------------------------------------
geom = {}
for f in sorted(glob.glob(f"{ROOT}/work/6d/out/chunk_*.jsonl")):
    for line in open(f):
        r = json.loads(line); geom[r.pop("_key")] = r
print(f"geometry records: {len(geom)}", file=sys.stderr)

rows = []
for cell in CELLS:
    b, g = cell.rsplit("_", 1)
    p = f"{ROOT}/runs/campaign/{cell}/inference_metrics/per_example_metrics.csv"
    for r in csv.DictReader(open(p)):
        key = f"{cell}|{r['example_id']}"
        rec = {"length_bin": b, "guidance": g, "cell": cell,
               "design_id": r["example_id"], "seed": r["seed"],
               "task": r["task"], "chain_of_interest": r["chain_of_interest"],
               "nsteps": r["generation.args.nsteps"],
               "designed_structure_path": r["designed_structure_path"],
               "refolded_structure_path": r.get("oracle_ppi.refolded_structure_path",""),
               "confidence_json_path": r.get("oracle_ppi.confidence_json_path","")}
        for k in AF3 + PREFILT + REPO + INLINE:
            rec[k.replace("oracle_ppi.","af3_").replace("refolded_backbone_rmsd.","")] = fnum(r.get(k))
        gm = geom.get(key, {"geom_ok": 0})
        for k in GEOMK:
            v = gm.get(k, "")
            rec[k] = v if v == "" else fnum(v)
        rec["_raw"] = r
        rows.append(rec)
print(f"metric rows: {len(rows)}", file=sys.stderr)
assert len(rows) == 9900, len(rows)
missing_geom = sum(1 for x in rows if x.get("geom_ok") != 1.0)
print(f"rows without a usable geometry record: {missing_geom}", file=sys.stderr)

# ---------------- the user's three criteria, per design -------------------------
for x in rows:
    legs = {}
    for name, col, d, th in CRIT:
        v = x["af3_" + col.split(".")[-1]] if col.startswith("oracle_ppi") else x["rmsd"]
        v = x["af3_min_ipae_coi"] if name=="min_ipae_coi" else x["af3_ptm_coi"] if name=="ptm_coi" else x["rmsd"]
        legs[name] = (v <= th) if d == "max" else (v >= th)
        x[f"pass_{name}"] = int(bool(legs[name]))
    x["n_criteria_failed"] = sum(1 for v in legs.values() if not v)
    x["pass_user_filter"] = int(x["n_criteria_failed"] == 0)
    x["failed_criterion"] = "" if x["n_criteria_failed"] != 1 else \
        [k for k, v in legs.items() if not v][0]

# ---------------- near-miss rule: nearest decile of that leg's failures --------
band = {}
for name, col, d, th in CRIT:
    key = {"min_ipae_coi":"af3_min_ipae_coi","ptm_coi":"af3_ptm_coi","rmsd":"rmsd"}[name]
    a = np.array([x[key] for x in rows], float)
    fails = a[a > th] if d == "max" else a[a < th]
    cut = np.percentile(fails, 10) if d == "max" else np.percentile(fails, 90)
    band[name] = (d, th, float(cut), len(fails))
for x in rows:
    x["near_miss"] = 0
    fc = x["failed_criterion"]
    if fc:
        key = {"min_ipae_coi":"af3_min_ipae_coi","ptm_coi":"af3_ptm_coi","rmsd":"rmsd"}[fc]
        d, th, cut, _ = band[fc]
        x["near_miss"] = int(x[key] <= cut) if d == "max" else int(x[key] >= cut)
    x["verdict"] = "pass" if x["pass_user_filter"] else ("near_miss" if x["near_miss"] else "fail")
    x["near_miss_margin"] = ""
    if x["near_miss"]:
        key = {"min_ipae_coi":"af3_min_ipae_coi","ptm_coi":"af3_ptm_coi","rmsd":"rmsd"}[fc]
        x["near_miss_margin"] = round(abs(x[key] - band[fc][1]), 4)
    # repo criterion, honestly separated
    x["repo_genuine_fail"] = int(x["ppi.pass"] == 0 and x["ppi.all_metrics_present"] == 1)
    x["repo_indeterminate"] = int(x["ppi.all_metrics_present"] == 0)

# ---------------- write the long CSV ------------------------------------------
outdir = f"{ROOT}/runs/campaign/analysis"; os.makedirs(outdir, exist_ok=True)
cols = (["length_bin","guidance","cell","design_id","seed","task","nsteps","chain_of_interest",
         "binder_length"]
        + [c for c in GEOMK if c != "binder_length"]
        + [k.replace("oracle_ppi.","af3_").replace("refolded_backbone_rmsd.","") for k in AF3]
        + [k for k in PREFILT] + INLINE + REPO
        + ["pass_min_ipae_coi","pass_ptm_coi","pass_rmsd","n_criteria_failed","failed_criterion",
           "pass_user_filter","near_miss","near_miss_margin","verdict",
           "repo_genuine_fail","repo_indeterminate",
           "designed_structure_path","refolded_structure_path","confidence_json_path"])
seen=set(); cols=[c for c in cols if not (c in seen or seen.add(c))]
p = f"{outdir}/designs_long.csv"
with open(p, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for x in rows: w.writerow(x)
print(f"\nWROTE {p}  ({len(rows)} rows x {len(cols)} cols)")

json.dump({"near_miss_rule":"nearest decile of that leg's failures",
           "bands":{k:{"direction":v[0],"threshold":v[1],"near_miss_cut":v[2],
                       "n_failing_leg":v[3],"margin":abs(v[2]-v[1])} for k,v in band.items()}},
          open(f"{outdir}/near_miss_rule.json","w"), indent=2)
print("near-miss bands:", json.dumps({k:[v[0],v[1],round(v[2],4)] for k,v in band.items()}))
