#!/usr/bin/env python
"""BLOCKING TEST -- analysis, controls, the threshold, and the agreement with the
epitope spot count.  Reads work/blocking/blocking_all.csv (the worker's output) and
work/physics/sets_physics.csv (count_of_22, group bar, folds, physics)."""
import sys, csv, json
import numpy as np
from scipy.stats import spearmanr, pearsonr, mannwhitneyu

sys.path.insert(0, "/path/to/PROJECT5/work/blocking")
ROOT = "/path/to/PROJECT5"
F = lambda x: float(x) if x not in ("", None) else float("nan")
I = lambda x: int(float(x))

blk = {(r["set"], r["design_id"]): r for r in csv.DictReader(open(f"{ROOT}/work/blocking/blocking_all.csv"))}
phy = {(r["set"], r["design_id"]): r for r in csv.DictReader(open(f"{ROOT}/work/physics/sets_physics.csv"))
       if r["set"] != "REF"}
rows = []
for k, b in blk.items():
    p = phy.get(k)
    if p is None:
        continue
    rows.append(dict(set=k[0], design_id=k[1], guidance=p["guidance"], cell=p["cell"],
                     binder_length=I(p["binder_length"]), fold_union=p["fold_union"],
                     count_of_22=I(p["count_of_22"]), group_bar=I(p["group_bar"]),
                     passed_group_bar=p["passed_group_bar"] == "1",
                     in_A_survivors=p["in_A_survivors"] == "1",
                     bsa_total=F(p["bsa_total"]), n_hbonds=F(p["n_hbonds_interface"]),
                     buns=F(p["n_buried_unsat_polar"]),
                     sup_rmsd=F(b["sup_rmsd"]), n_clash=I(b["n_clash_2p5"]),
                     n_contact=I(b["n_contact_4p0"]), mind=F(b["min_dist_binder_pd1"]),
                     occl=F(b["occl_frac"]), occl_raw=F(b["occl_frac_raw"]),
                     epi_blocked=I(b["n_epitope_blocked"]), epi_denom=I(b["epitope_denom"])))
print(f"merged {len(rows)} rows ({len(blk)} blocking, {len(phy)} physics)")
SETS = ["A", "B", "C", "D", "E"]
by = {s: [r for r in rows if r["set"] == s] for s in SETS}
surv = [r for r in rows if r["set"] == "A" and r["in_A_survivors"]]
print(f"set A survivors (the 93): {len(surv)}")

W = 104
def hdr(t):
    print("\n" + "=" * W); print(t); print("=" * W)

# ---------------- CONTROLS ----------------
hdr("CONTROLS -- the measure is checked against cases whose answer is known in advance")
import blocking_worker as bw
# POSITIVE: PD-L1 itself as the blocker.  BNAT was DEFINED as burial by PD-L1, so a
# formula that is right must return exactly 1.0.  Non-degenerate (different atoms),
# unlike using PD-1's own coordinates as the binder (identical atoms -> freesasa NaN).
cx = bw.XB + bw.XA
sB = bw.sasa(cx)[:bw.XB.array_length()]
bb = np.clip(bw.sB_alone - sB, 0, None)
pos = float(np.minimum(bb[bw.NAT_MASK], bw.BNAT[bw.NAT_MASK]).sum() / bw.BNAT_TOT)
print(f"POSITIVE control, PD-L1 as the blocker:            occl_frac = {pos:.6f}   (must be 1.000000)")
assert abs(pos - 1.0) < 1e-9
# and the epitope leg on PD-1 itself, from the worker's own self-run
print(f"POSITIVE control, PD-1 as the blocker, epitope leg: {bw.one(('c','CTRL',bw.CIF4Z))['n_epitope_blocked']}/"
      f"{len(bw.EP_DENOM)} blocked (must be all of them).  Its occlusion leg is NaN by")
print("   construction -- a bit-identical copy of PD-1 sits at distance 0 from itself and")
print("   Lee-Richards is undefined there; that is why PD-L1 is used as the positive control.")
# NEGATIVE: the designs 8D found that pass AF3 while touching NONE of the 22 epitope residues
neg = [r for r in rows if r["count_of_22"] == 0]
if neg:
    o = np.array([r["occl"] for r in neg]); c = np.array([r["n_clash"] for r in neg])
    print(f"NEGATIVE control, the {len(neg)} designs that touch NONE of the 22 epitope residues:")
    print(f"   occl_frac  median {np.median(o):.4f}  max {o.max():.4f}   clashes<2.5A  median {np.median(c):.0f}  max {c.max():.0f}")
print(f"\nepitope denominator is {rows[0]['epi_denom']}/22, not 22: residue "
      f"{sorted(set(bw.EPITOPE_AUTH) - set(bw.EP_DENOM))} is inside the 5 A epitope "
      f"(ILE126, min dist 4.87 A)\n   but buries <= {bw.ANAT_FLOOR} A^2 of area against PD-1, so there is nothing for a binder to take.")

# ---------------- ALIGNMENT ----------------
hdr("1. SUPERPOSITION RMSD -- is the alignment sound?  (PD-L1 is held by C_CRDGRP, so it must be small)")
print(f"{'set':4} {'src':13} {'n':>5} {'min':>7} {'med':>7} {'p90':>7} {'p99':>7} {'max':>7} {'>1.0 A':>8} {'%':>6}")
SRC = {"A": "AF3_refolded", "B": "AF3_refolded", "C": "AF2_model1", "D": "AF3_refolded", "E": "AF3_refolded"}
for s in SETS:
    v = np.array([r["sup_rmsd"] for r in by[s]])
    n_hi = int((v > 1.0).sum())
    print(f"{s:4} {SRC[s]:13} {len(v):>5} {v.min():7.3f} {np.median(v):7.3f} "
          f"{np.percentile(v,90):7.3f} {np.percentile(v,99):7.3f} {v.max():7.3f} {n_hi:>8} {100*n_hi/len(v):5.1f}%")
allv = np.array([r["sup_rmsd"] for r in rows])
print(f"{'ALL':4} {'':13} {len(allv):>5} {allv.min():7.3f} {np.median(allv):7.3f} "
      f"{np.percentile(allv,90):7.3f} {np.percentile(allv,99):7.3f} {allv.max():7.3f} "
      f"{int((allv>1.0).sum()):>8} {100*(allv>1.0).mean():5.1f}%")
flag = [r for r in rows if r["sup_rmsd"] > 1.0]
print(f"\nFLAGGED: {len(flag)} designs align worse than 1.0 A.  Their blocking numbers are kept in the")
print("CSV but excluded from every statistic below, and the exclusion is reported, not silent.")
if flag:
    fo = np.array([r["occl"] for r in flag]); ko = np.array([r["occl"] for r in rows if r["sup_rmsd"] <= 1.0])
    u, pv = mannwhitneyu(fo, ko, alternative="two-sided")
    print(f"   flagged occl median {np.median(fo):.4f} vs kept {np.median(ko):.4f}, Mann-Whitney p={pv:.2e}")
    from collections import Counter
    print("   flagged by set:", dict(Counter(r['set'] for r in flag)))
good = [r for r in rows if r["sup_rmsd"] <= 1.0]
gby = {s: [r for r in good if r["set"] == s] for s in SETS}
gsurv = [r for r in surv if r["sup_rmsd"] <= 1.0]
print(f"   kept: {len(good)} designs; set A survivors kept {len(gsurv)}/{len(surv)}")

# ---------------- MEASURES ----------------
hdr("2. CLASHES AND CONTACTS against the real PD-1 (heavy atom pairs, after the transform)")
print(f"{'set':4} {'n':>5} | {'clashes <2.5 A':>28} | {'contacts <4.0 A':>24} | {'min d':>7} | {'>=1 clash':>10}")
print(f"{'':4} {'':5} | {'med':>8} {'Q1':>8} {'Q3':>8} | {'med':>8} {'Q1':>7} {'Q3':>7} | {'med':>7} | {'':10}")
def q(v, p): return np.percentile(v, p)
for s in SETS + ["SURV"]:
    g = gsurv if s == "SURV" else gby[s]
    cl = np.array([r["n_clash"] for r in g]); ct = np.array([r["n_contact"] for r in g])
    md = np.array([r["mind"] for r in g])
    print(f"{s:4} {len(g):>5} | {np.median(cl):8.0f} {q(cl,25):8.0f} {q(cl,75):8.0f} | "
          f"{np.median(ct):8.0f} {q(ct,25):7.0f} {q(ct,75):7.0f} | {np.median(md):7.2f} | "
          f"{100*(cl>=1).mean():9.1f}%")

hdr("3. OCCLUSION -- the blocking number.  Fraction of PD-1's OWN 804.1 A^2 binding surface\n   that the design buries instead.  1.000 = PD-L1 itself (positive control).")
print(f"{'set':4} {'n':>5} {'min':>7} {'Q1':>7} {'med':>7} {'Q3':>7} {'max':>7} {'mean':>7} | {'raw med':>8} | "
      f"{'>=0.3':>7} {'>=0.5':>7} {'>=0.7':>7}")
for s in SETS + ["SURV"]:
    g = gsurv if s == "SURV" else gby[s]
    v = np.array([r["occl"] for r in g]); rw = np.array([r["occl_raw"] for r in g])
    print(f"{s:4} {len(g):>5} {v.min():7.3f} {q(v,25):7.3f} {np.median(v):7.3f} {q(v,75):7.3f} "
          f"{v.max():7.3f} {v.mean():7.3f} | {np.median(rw):8.3f} | "
          f"{100*(v>=.3).mean():6.1f}% {100*(v>=.5).mean():6.1f}% {100*(v>=.7).mean():6.1f}%")

hdr("4. EPITOPE RESIDUES BURIED BEYOND PD-1's REACH (binder takes >= 50 % of the area PD-1 used)")
print(f"{'set':4} {'n':>5} {'min':>5} {'Q1':>5} {'med':>5} {'Q3':>5} {'max':>5} {'mean':>6}  (denominator 21)")
for s in SETS + ["SURV"]:
    g = gsurv if s == "SURV" else gby[s]
    v = np.array([r["epi_blocked"] for r in g])
    print(f"{s:4} {len(g):>5} {v.min():5.0f} {q(v,25):5.0f} {np.median(v):5.0f} {q(v,75):5.0f} {v.max():5.0f} {v.mean():6.2f}")

# ---------------- THRESHOLD ----------------
hdr("5. THE BLOCKING CALL -- threshold chosen from the data, then stated")
v = np.array([r["occl"] for r in good]); cl = np.array([r["n_clash"] for r in good])
print("occl_frac histogram over all kept designs (bin width 0.05):")
h, e = np.histogram(v, bins=np.arange(0, 1.0001, 0.05))
for i in range(len(h)):
    print(f"   {e[i]:.2f}-{e[i+1]:.2f} {h[i]:6d} {'#'*int(60*h[i]/max(h.max(),1))}")
print(f"\nhard steric overlap is near-universal: {100*(cl>=1).mean():.2f} % of kept designs have at")
print(f"least one binder-PD-1 heavy-atom pair under 2.5 A, and the median design has "
      f"{np.median(cl):.0f} such pairs.")
print("So a clash-only call would be a near-constant yes and could not discriminate; the graded")
print("quantity has to carry the call.  Threshold adopted:")
print("\n   BLOCKS  <=>  occl_frac >= 0.50  AND  at least one heavy-atom pair < 2.5 A\n")
print("Justification, in order:")
print(" (a) 0.50 is the point at which the binder covers MORE of PD-1's binding surface than it")
print("     leaves free, so PD-1's residual accessible footprint is smaller than its occluded one.")
print(" (b) It is not read off a gap in the histogram above -- the distribution is unimodal, so no")
print("     threshold is natural and any cut is a convention.  Reported as a convention.")
print(" (c) The clash conjunct makes the call mechanistic rather than purely area-based: a design")
print("     could in principle shade PD-1's surface without occupying its space.")
print(" (d) Sensitivity at 0.3 / 0.5 / 0.7 is given in section 3 so the call can be re-read at any cut.")
for s in SETS + ["SURV"]:
    g = gsurv if s == "SURV" else gby[s]
    b = [r for r in g if r["occl"] >= 0.5 and r["n_clash"] >= 1]
    print(f"   set {s:4} BLOCKS: {len(b):5d} / {len(g):5d} = {100*len(b)/len(g):5.1f} %")

# ---------------- AGREEMENT ----------------
hdr("6. DOES BLOCKING AGREE WITH THE EPITOPE SPOT COUNT WE HAVE BEEN FILTERING ON?")
print(f"{'set':6} {'n':>5} | {'rho(occl, count_of_22)':>23} {'p':>10} | {'rho(epi_blocked, c22)':>22} {'p':>10}")
for s in SETS + ["SURV"]:
    g = gsurv if s == "SURV" else gby[s]
    a = np.array([r["occl"] for r in g]); c = np.array([r["count_of_22"] for r in g], float)
    eb = np.array([r["epi_blocked"] for r in g], float)
    r1, p1 = spearmanr(a, c); r2, p2 = spearmanr(eb, c)
    print(f"{s:6} {len(g):>5} | {r1:+23.3f} {p1:10.2e} | {r2:+22.3f} {p2:10.2e}")
a = np.array([r["occl"] for r in good]); c = np.array([r["count_of_22"] for r in good], float)
eb = np.array([r["epi_blocked"] for r in good], float)
r1, p1 = spearmanr(a, c); rp, pp = pearsonr(a, c); r2, p2 = spearmanr(eb, c)
print(f"{'POOLED':6} {len(good):>5} | {r1:+23.3f} {p1:10.2e} | {r2:+22.3f} {p2:10.2e}")
print(f"   pooled Pearson(occl, count_of_22) = {rp:+.3f}")
r3, p3 = spearmanr(a, eb)
print(f"   pooled Spearman(occl, epi_blocked) = {r3:+.3f}  p={p3:.2e}   (the two blocking legs agree with each other)")
print("\nagreement as a 2x2.  'high spots' = clears its own group's bar (19/20/21);")
print("'blocks' = the call above.")
tp = sum(1 for r in good if r["passed_group_bar"] and r["occl"] >= .5 and r["n_clash"] >= 1)
fp = sum(1 for r in good if r["passed_group_bar"] and not (r["occl"] >= .5 and r["n_clash"] >= 1))
fn = sum(1 for r in good if not r["passed_group_bar"] and r["occl"] >= .5 and r["n_clash"] >= 1)
tn = sum(1 for r in good if not r["passed_group_bar"] and not (r["occl"] >= .5 and r["n_clash"] >= 1))
print(f"                    blocks   does not     total")
print(f"   clears bar      {tp:7d} {fp:10d} {tp+fp:9d}")
print(f"   fails bar       {fn:7d} {tn:10d} {fn+tn:9d}")
print(f"   total           {tp+fn:7d} {fp+tn:10d} {len(good):9d}")
if (tp+fp) and (tp+fn):
    print(f"   of bar-clearers, blocking: {tp}/{tp+fp} = {100*tp/(tp+fp):.1f} %")
    print(f"   of blockers, bar-clearing: {tp}/{tp+fn} = {100*tp/(tp+fn):.1f} %")

hdr("7. THE DISAGREEMENTS, NAMED")
occ_hi = np.percentile(a, 90); occ_lo = np.percentile(a, 10)
print(f"bands from the kept population: occl_frac p90 = {occ_hi:.3f}, p10 = {occ_lo:.3f}")
print(f"\n(i) HIGH SPOTS, LOW BLOCKING -- clears its group's bar yet occl_frac <= p10 ({occ_lo:.3f}).")
print("    These are the designs the spot filter would keep and the blocking test would not.")
g1 = sorted([r for r in good if r["passed_group_bar"] and r["occl"] <= occ_lo], key=lambda r: r["occl"])
print(f"    n = {len(g1)}")
H = f"    {'set':4} {'design_id':52} {'guid':7} {'L':>4} {'c22':>4} {'bar':>4} {'occl':>6} {'epi':>5} {'clash':>6} {'BSA':>7}"
if g1: print(H)
for r in g1[:25]:
    print(f"    {r['set']:4} {r['design_id'][:52]:52} {r['guidance']:7} {r['binder_length']:>4} "
          f"{r['count_of_22']:>4} {r['group_bar']:>4} {r['occl']:6.3f} {r['epi_blocked']:>5} {r['n_clash']:>6} {r['bsa_total']:7.0f}")
print(f"\n(ii) LOW SPOTS, HIGH BLOCKING -- fails its group's bar yet occl_frac >= p90 ({occ_hi:.3f}).")
print("     These are the designs the spot filter discarded and the blocking test would keep.")
g2 = sorted([r for r in good if not r["passed_group_bar"] and r["occl"] >= occ_hi],
            key=lambda r: -r["occl"])
print(f"     n = {len(g2)}")
if g2: print(H)
for r in g2[:25]:
    print(f"    {r['set']:4} {r['design_id'][:52]:52} {r['guidance']:7} {r['binder_length']:>4} "
          f"{r['count_of_22']:>4} {r['group_bar']:>4} {r['occl']:6.3f} {r['epi_blocked']:>5} {r['n_clash']:>6} {r['bsa_total']:7.0f}")
print("\n(iii) the single most extreme design on each side:")
for lab, lst in (("highest occlusion anywhere", sorted(good, key=lambda r: -r["occl"])[:5]),
                 ("highest count_of_22 but lowest occlusion", sorted([r for r in good if r['count_of_22']>=20], key=lambda r: r["occl"])[:5])):
    print(f"   {lab}:")
    for r in lst:
        print(f"      {r['set']} {r['design_id'][:50]:50} c22={r['count_of_22']:>2} occl={r['occl']:.3f} "
              f"epi={r['epi_blocked']:>2} clash={r['n_clash']:>5} L={r['binder_length']}")

hdr("8. BLOCKING vs the other things we have measured (pooled, kept designs)")
for col, lab in (("bsa_total", "buried area"), ("n_hbonds", "interface H-bonds"),
                 ("buns", "buried unsat polars"), ("binder_length", "binder length"),
                 ("epi_blocked", "epitope residues blocked"), ("n_contact", "contacts <4 A")):
    x = np.array([r[col] for r in good], float)
    rr, pv = spearmanr(a, x)
    print(f"   Spearman(occl_frac, {lab:26}) = {rr:+.3f}   p={pv:.2e}")
by_g = {}
for r in good:
    by_g.setdefault(r["guidance"], []).append(r)
print("\n   occl_frac by guidance (kept designs, all sets pooled):")
for gname in ("nohot", "focused", "spread"):
    gg = np.array([r["occl"] for r in by_g.get(gname, [])])
    if len(gg):
        print(f"      {gname:8} n={len(gg):5d}  med {np.median(gg):.3f}  Q1 {q(gg,25):.3f}  Q3 {q(gg,75):.3f}  "
              f"blocks {100*np.mean([(r['occl']>=.5 and r['n_clash']>=1) for r in by_g[gname]]):5.1f}%")

# ---------------- CSV ----------------
out = f"{ROOT}/work/blocking/blocking_sets.csv"
COLS = ["set", "design_id", "measure_source", "guidance", "cell", "binder_length", "fold_union",
        "count_of_22", "group_bar", "passed_group_bar", "in_A_survivors", "sup_rmsd",
        "alignment_ok", "n_clash_2p5", "n_contact_4p0", "min_dist_binder_pd1",
        "pd1_residues_contacted", "occl_frac", "occl_frac_raw", "n_epitope_blocked",
        "epitope_denom", "blocks", "bsa_total", "n_hbonds_interface", "n_buried_unsat_polar",
        "blocked_ids"]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS); w.writeheader()
    for r in sorted(rows, key=lambda r: (r["set"], -r["occl"])):
        b = blk[(r["set"], r["design_id"])]
        w.writerow({"set": r["set"], "design_id": r["design_id"], "measure_source": SRC[r["set"]],
                    "guidance": r["guidance"], "cell": r["cell"], "binder_length": r["binder_length"],
                    "fold_union": r["fold_union"], "count_of_22": r["count_of_22"],
                    "group_bar": r["group_bar"], "passed_group_bar": int(r["passed_group_bar"]),
                    "in_A_survivors": int(r["in_A_survivors"]), "sup_rmsd": r["sup_rmsd"],
                    "alignment_ok": int(r["sup_rmsd"] <= 1.0), "n_clash_2p5": r["n_clash"],
                    "n_contact_4p0": r["n_contact"], "min_dist_binder_pd1": r["mind"],
                    "pd1_residues_contacted": b["pd1_residues_contacted"],
                    "occl_frac": r["occl"], "occl_frac_raw": r["occl_raw"],
                    "n_epitope_blocked": r["epi_blocked"], "epitope_denom": r["epi_denom"],
                    "blocks": int(r["occl"] >= .5 and r["n_clash"] >= 1 and r["sup_rmsd"] <= 1.0),
                    "bsa_total": round(r["bsa_total"], 2), "n_hbonds_interface": int(r["n_hbonds"]),
                    "n_buried_unsat_polar": int(r["buns"]), "blocked_ids": b["blocked_ids"]})
print(f"\nwrote {out}  {len(rows)} rows, {len(COLS)} cols")
json.dump({"n": len(rows), "kept": len(good), "flagged": len(flag),
           "pos_control_occl": pos, "spearman_occl_c22": [r1, p1],
           "spearman_epiblocked_c22": [r2, p2],
           "blocks_by_set": {s: [sum(1 for r in gby[s] if r["occl"] >= .5 and r["n_clash"] >= 1), len(gby[s])] for s in SETS},
           "disagree_hi_spots_lo_block": [[r["set"], r["design_id"], r["count_of_22"], r["occl"]] for r in g1],
           "disagree_lo_spots_hi_block": [[r["set"], r["design_id"], r["count_of_22"], r["occl"]] for r in g2[:60]]},
          open(f"{ROOT}/work/blocking/blocking_summary.json", "w"), indent=1)
print("wrote work/blocking/blocking_summary.json")
