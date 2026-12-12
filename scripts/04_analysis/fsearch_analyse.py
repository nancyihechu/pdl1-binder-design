#!/usr/bin/env python
"""TM-score of all 9,900 designed binder backbones (plus B2, a Job 7 child) against
PD-1 chain B, with a specificity control against PD-L1 chain A.

Three TM-scores, because foldseek emits all three and they answer different questions:
  ttmscore    normalised by the TARGET (PD-1, 106 res) -- "how much of PD-1's fold is
              reproduced".  HEADLINE: TM-score convention normalises by the reference.
  qtmscore    normalised by the QUERY (design) length -- flatters short designs.
  alntmscore  normalised over the alignment only.
The >= 0.5 bar is the same-fold convention and the same number this project's foldseek
fold clustering uses as --tmscore-threshold.
"""
import csv, json, re, statistics as st
P5 = "/path/to/PROJECT5"
COLS = ("query target qlen tlen alnlen qtmscore ttmscore alntmscore rmsd lddt "
        "fident nident evalue prob").split()
B2ID = "pdl1_96_120_spread_8_job1_generated_rep10_job0"
CAND = {"B1": "pdl1_50_70_spread_11_job2", "B2": B2ID,
        "B3": "pdl1_71_95_spread_124_job0", "S13": "pdl1_71_95_spread_13_job3"}
IFLOAT = ("qtmscore ttmscore alntmscore rmsd lddt fident evalue prob").split()

def load(path):
    out = {}
    with open(path) as fh:
        for ln in fh:
            d = dict(zip(COLS, ln.rstrip("\n").split("\t")))
            did = d["query"].split("__", 1)[1] if "__" in d["query"] else d["query"]
            for k in ("qlen", "tlen", "alnlen", "nident"):
                d[k] = int(d[k])
            for k in IFLOAT:
                d[k] = float(d[k])
            out.setdefault(d["target"], {})[did] = d
    return out

R = load(f"{P5}/work/fsearch/pd1_tm.m8")
for t, v in R.items():
    assert len(v) == 9900, (t, len(v))
X = load(f"{P5}/work/fsearch/pd1_tm_extra.m8")
for t in R:                                   # fold B2 in; controls kept apart
    R[t][B2ID] = X[t][B2ID]
CTRL = load(f"{P5}/work/fsearch/pdl1_tm.m8")["pdl1_4zqk_A"]
assert len(CTRL) == 9900

out = {"queries": {t: len(v) for t, v in R.items()},
       "note": "every query aligned against every target (--exhaustive-search 1); "
               "nothing dropped by a prefilter. B2 is a Job 7 child and is NOT one of "
               "the 9,900, so it was staged and searched separately and is excluded "
               "from every distribution below.",
       "positive_controls": {
           f"{q}|{t}": {k: X[t][q][k] for k in ("ttmscore", "qtmscore", "rmsd", "lddt",
                                                "fident", "alnlen")}
           for t in X for q in X[t] if q.startswith("pd1_")}}

def dist(vals):
    s = sorted(vals); n = len(s); q = lambda p: s[min(n - 1, int(p * n))]
    return dict(n=n, min=s[0], p05=q(.05), p25=q(.25), median=s[n // 2], p75=q(.75),
                p95=q(.95), p99=q(.99), max=s[-1], mean=sum(s) / n, sd=st.pstdev(s))

BARS = (0.3, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 0.8)
POP = {"pd1_4zqk_B": {k: v for k, v in R["pd1_4zqk_B"].items() if k != B2ID},
       "pd1_4zqk_B_full": {k: v for k, v in R["pd1_4zqk_B_full"].items() if k != B2ID},
       "pdl1_4zqk_A__CONTROL": CTRL}
out["distribution"] = {}
for t, v in POP.items():
    assert len(v) == 9900, (t, len(v))
    e = {}
    for m in ("ttmscore", "qtmscore", "alntmscore"):
        vals = [d[m] for d in v.values()]
        e[m] = dist(vals)
        e[m]["ge"] = {f"{b:.2f}": sum(1 for x in vals if x >= b) for b in BARS}
    for m in ("rmsd", "lddt", "fident", "alnlen"):
        e[m] = dist([d[m] for d in v.values()])
    ge = [d for d in v.values() if d["ttmscore"] >= 0.5]
    e["subset_ttm_ge_0p5"] = {
        "n": len(ge),
        "median_alnlen": st.median([d["alnlen"] for d in ge]) if ge else None,
        "median_rmsd": st.median([d["rmsd"] for d in ge]) if ge else None,
        "median_lddt": st.median([d["lddt"] for d in ge]) if ge else None,
        "median_fident": st.median([d["fident"] for d in ge]) if ge else None,
        "median_qlen": st.median([d["qlen"] for d in ge]) if ge else None}
    out["distribution"][t] = e

out["hist_ttmscore_0p05"] = {}
for t, v in POP.items():
    h = {}
    for d in v.values():
        b = int(min(d["ttmscore"], 0.9999) / 0.05)
        key = f"{b*0.05:.2f}-{(b+1)*0.05:.2f}"
        h[key] = h.get(key, 0) + 1
    out["hist_ttmscore_0p05"][t] = dict(sorted(h.items()))

# PD-1 vs the PD-L1 control, paired on the design
pairs = [(R["pd1_4zqk_B"][k]["ttmscore"], CTRL[k]["ttmscore"]) for k in CTRL]
dd = [a - b for a, b in pairs]
out["specificity_control"] = {
    "what": "same designs, same settings, target = PD-L1 chain A (115 res, a DIFFERENT "
            "Ig V-set domain from the same crystal). If the designs score as high here, "
            "a high TM against PD-1 means 'Ig-sized domain', not 'PD-1-like'.",
    "median_ttm_vs_pd1": st.median([a for a, _ in pairs]),
    "median_ttm_vs_pdl1": st.median([b for _, b in pairs]),
    "median_paired_delta_pd1_minus_pdl1": st.median(dd),
    "n_higher_vs_pd1": sum(1 for d in dd if d > 0),
    "ge0p5_vs_pd1": sum(1 for a, _ in pairs if a >= 0.5),
    "ge0p5_vs_pdl1": sum(1 for _, b in pairs if b >= 0.5),
    "ge0p5_both": sum(1 for a, b in pairs if a >= 0.5 and b >= 0.5)}

out["candidates"] = {}
for lab, did in CAND.items():
    e = {"design_id": did,
         "in_the_9900": did != B2ID,
         "binder_length": R["pd1_4zqk_B"][did]["qlen"]}
    for t, v in (("pd1_4zqk_B", R["pd1_4zqk_B"]), ("pd1_4zqk_B_full", R["pd1_4zqk_B_full"]),
                 ("pdl1_4zqk_A__CONTROL", CTRL)):
        if did in v:
            e[t] = {k: v[did][k] for k in ("ttmscore", "qtmscore", "alntmscore", "alnlen",
                                           "rmsd", "lddt", "fident", "nident", "prob")}
    # percentile within the 9,900 on the headline metric
    vals = sorted(d["ttmscore"] for d in POP["pd1_4zqk_B"].values())
    x = R["pd1_4zqk_B"][did]["ttmscore"]
    e["percentile_in_9900_ttm_vs_pd1"] = 100.0 * sum(1 for y in vals if y <= x) / len(vals)
    out["candidates"][lab] = e

crys = POP["pd1_4zqk_B"]
top = sorted(crys.items(), key=lambda kv: -kv[1]["ttmscore"])[:25]
out["top25_ttmscore"] = [
    {"design_id": k, "guidance": k.split("_")[3] if len(k.split("_")) > 3 else "",
     "ttmscore": d["ttmscore"], "qtmscore": d["qtmscore"], "qlen": d["qlen"],
     "alnlen": d["alnlen"], "rmsd": d["rmsd"], "lddt": d["lddt"],
     "fident": d["fident"], "ttm_vs_pdl1_control": CTRL[k]["ttmscore"]}
    for k, d in top]

# the Phase 14 Ig-motif designs, re-derived from the same two regexes
M1, M2 = re.compile(r"[ST]EG..[AS][TS].TC"), re.compile(r"D.G[TV]Y.C")
bp = {r["design_id"]: r["binder_seq"].strip().upper()
      for r in csv.DictReader(open(f"{P5}/work/physics/bothpass_physics.csv"))}
ig = sorted(k for k, s in bp.items() if M1.search(s) and M2.search(s))
out["ig_motif_designs"] = {
    "regexes": [M1.pattern, M2.pattern], "n": len(ig),
    "per_design": {k: {"ttm_vs_pd1": crys[k]["ttmscore"],
                       "ttm_vs_pdl1_control": CTRL[k]["ttmscore"],
                       "rmsd": crys[k]["rmsd"], "qlen": crys[k]["qlen"]} for k in ig},
    "median_ttm_vs_pd1": st.median([crys[k]["ttmscore"] for k in ig]) if ig else None,
    "population_median_ttm_vs_pd1": out["distribution"]["pd1_4zqk_B"]["ttmscore"]["median"]}

# by guidance and length bin
by = {}
for k, d in crys.items():
    p = k.split("_")
    g = "nohot" if "nohot" in k else ("focused" if "focused" in k else "spread")
    b = "50_70" if "_50_70_" in k else ("71_95" if "_71_95_" in k else "96_120")
    by.setdefault((g, b), []).append(d["ttmscore"])
out["by_cell"] = {f"{g}|{b}": {"n": len(v), "median": st.median(v),
                               "ge0p5": sum(1 for x in v if x >= 0.5)}
                  for (g, b), v in sorted(by.items())}
out["verification"] = json.load(open(f"{P5}/work/fsearch/verify_tm.json"))

json.dump(out, open(f"{P5}/work/fsearch/tm_summary.json", "w"), indent=1)
with open(f"{P5}/work/fsearch/pd1_tm_per_design.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["design_id", "in_the_9900", "qlen", "ttm_pd1_crystal", "qtm_pd1_crystal",
                "alntm_pd1_crystal", "alnlen_pd1", "rmsd_pd1", "lddt_pd1", "fident_pd1",
                "ttm_pd1_modeller", "ttm_pdl1_control"])
    for k in sorted(set(crys) | {B2ID}):
        c = R["pd1_4zqk_B"][k]; m = R["pd1_4zqk_B_full"][k]
        ct = CTRL.get(k)
        w.writerow([k, int(k != B2ID), c["qlen"], f"{c['ttmscore']:.4f}",
                    f"{c['qtmscore']:.4f}", f"{c['alntmscore']:.4f}", c["alnlen"],
                    f"{c['rmsd']:.3f}", f"{c['lddt']:.4f}", f"{c['fident']:.4f}",
                    f"{m['ttmscore']:.4f}",
                    f"{ct['ttmscore']:.4f}" if ct else ""])
print("wrote work/fsearch/tm_summary.json + pd1_tm_per_design.csv")
d = out["distribution"]["pd1_4zqk_B"]["ttmscore"]
print(f"ttm vs PD-1 crystal: median {d['median']:.3f} p95 {d['p95']:.3f} max {d['max']:.3f}")
print("  >=0.5:", d["ge"]["0.50"], " >=0.6:", d["ge"]["0.60"], " >=0.7:", d["ge"]["0.70"])
c = out["distribution"]["pdl1_4qzk_A__CONTROL"] if False else out["distribution"]["pdl1_4zqk_A__CONTROL"]["ttmscore"]
print(f"CONTROL ttm vs PD-L1: median {c['median']:.3f} >=0.5 {c['ge']['0.50']}")
for lab in ("B1", "B2", "B3", "S13"):
    e = out["candidates"][lab]
    p = e["pd1_4zqk_B"]
    print(f"  {lab} {e['design_id'][:46]:46s} L={e['binder_length']:3d} "
          f"ttm {p['ttmscore']:.3f} qtm {p['qtmscore']:.3f} rmsd {p['rmsd']:.2f} "
          f"pct {e['percentile_in_9900_ttm_vs_pd1']:.0f}")
print("Ig-motif designs:", out["ig_motif_designs"]["n"],
      "median ttm", out["ig_motif_designs"]["median_ttm_vs_pd1"])
