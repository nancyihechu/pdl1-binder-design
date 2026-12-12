#!/usr/bin/env python
"""Phase 14 steps 3 and 4: pairwise identity among the candidates, and every binder
against PD-1.

PD-1 reference sequence: chain B of 4ZQK.  Two versions are used and reported, because
they differ and the difference matters:
  STRUCT  the 106 residues present in the MODELLER-completed structure the whole
          project has used (work/physics/ref4zqk.json `binder_seq`), i.e. what was
          actually simulated and measured;
  DEPOS   entity 2's full `_entity_poly.pdbx_seq_one_letter_code` as deposited in
          downloads/4zqk/4zqk.cif (UNP 33-150), which includes the residues that are
          unmodelled in the crystal.

Alignment: Biopython 1.88 `PairwiseAligner`, BLOSUM62, open -11 extend -1 -- the BLAST
defaults -- run in LOCAL mode (Smith-Waterman), which is the right mode for "is any part
of this binder PD-1-like".  Global (Needleman-Wunsch) numbers are reported alongside for
the four candidates.

Two identities are reported for every pair, because one number alone is misleading
between sequences of different length:
  id_aln    identical columns / aligned columns        (how similar the aligned part is)
  id_short  identical columns / length of the SHORTER sequence  (how much of the smaller
            protein is accounted for)
Coverage is the aligned length as a fraction of each sequence.
"""
import csv, json, re
from Bio.Align import PairwiseAligner, substitution_matrices
P5 = "/path/to/PROJECT5"

def aligner(mode):
    a = PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.open_gap_score, a.extend_gap_score, a.mode = -11, -1, mode
    return a
LOC, GLO = aligner("local"), aligner("global")

def stats(a, s1, s2):
    aln = a.align(s1, s2)[0]
    A, B = aln[0], aln[1]
    cols = len(A)
    ident = sum(1 for x, y in zip(A, B) if x == y and x != "-")
    algn = sum(1 for x, y in zip(A, B) if x != "-" and y != "-")
    return dict(score=float(aln.score), columns=cols, aligned=algn, identical=ident,
                id_aln=ident / algn if algn else 0.0,
                id_short=ident / min(len(s1), len(s2)),
                cov_1=algn / len(s1), cov_2=algn / len(s2))

# ---------- sequences ----------
BP = {r["design_id"]: r["binder_seq"].strip().upper()
      for r in csv.DictReader(open(f"{P5}/work/physics/bothpass_physics.csv"))}
SETS = {r["design_id"]: r["binder_seq"].strip().upper()
        for r in csv.DictReader(open(f"{P5}/work/physics/sets_physics.csv"))
        if r["set"] == "B"}
J7 = {(r["child_id"], r["source"]): r["binder_seq"].strip().upper()
      for r in csv.DictReader(open(f"{P5}/work/job7/children_scored.csv"))}
ref = json.load(open(f"{P5}/work/physics/ref4zqk.json"))
PD1_STRUCT = ref["binder_seq"].strip().upper()

txt = open(f"{P5}/downloads/4zqk/4zqk.cif").read()
m = re.search(r"_entity_poly\.pdbx_seq_one_letter_code\s", txt)
blk = txt[m.start():m.start() + 4000]
cand = re.findall(r";\s*([A-Z\s]+?)\s*;", blk)
PD1_DEPOS = None
for c in cand:
    c2 = re.sub(r"\s", "", c)
    if "NPPTFSPALL" in c2:
        PD1_DEPOS = c2
assert PD1_DEPOS, "could not read entity 2 from the deposited CIF"
print(f"PD-1 reference sequences")
print(f"  STRUCT (modelled, the one this project used) : {len(PD1_STRUCT)} aa")
print(f"  DEPOS  (deposited entity 2, UNP 33-150)      : {len(PD1_DEPOS)} aa")
print(f"  STRUCT is a subsequence of DEPOS             : "
      f"{PD1_STRUCT in PD1_DEPOS}")
_d = stats(LOC, PD1_STRUCT, PD1_DEPOS)
print(f"  STRUCT vs DEPOS, local                       : "
      f"{_d['identical']}/{_d['aligned']} identical = {_d['id_aln']:.4f}")
print(f"  -> they are the same protein; DEPOS carries the 12 residues unmodelled in the")
print(f"     crystal, and 4ZQK's PD-1 carries the C93S point mutation (Phase 3).")

CAND = {
    "B1  pdl1_50_70_spread_11_job2": BP["pdl1_50_70_spread_11_job2"],
    "B2  spread_8_job1 rep10 child": J7[("pdl1_96_120_spread_8_job1_generated_rep10_job0",
                                         "pd07_s8")],
    "B3  pdl1_71_95_spread_124_job0": SETS["pdl1_71_95_spread_124_job0"],
    "    pdl1_71_95_spread_13_job3": SETS["pdl1_71_95_spread_13_job3"],
}
print("\n=== 3. PAIRWISE BETWEEN THE FOUR CANDIDATES (local, BLOSUM62) ===")
for k, v in CAND.items():
    print(f"  {k:34s} {len(v):3d} aa")
print(f"\n  {'pair':48s} {'id_aln':>7s} {'id_short':>9s} {'aligned':>8s} "
      f"{'cov A':>6s} {'cov B':>6s} {'global id_aln':>14s}")
ks = list(CAND)
pw = {}
for i in range(len(ks)):
    for j in range(i + 1, len(ks)):
        a, b = ks[i], ks[j]
        L = stats(LOC, CAND[a], CAND[b]); G = stats(GLO, CAND[a], CAND[b])
        pw[f"{a.strip()} vs {b.strip()}"] = dict(local=L, global_=G)
        print(f"  {a.split()[0]+' x '+b.split()[0]:48s} {L['id_aln']:7.3f} "
              f"{L['id_short']:9.3f} {L['aligned']:8d} {L['cov_1']:6.2f} "
              f"{L['cov_2']:6.2f} {G['id_aln']:14.3f}")

print("\n=== 4. AGAINST PD-1 ===")
rows = []
for d, s in BP.items():
    st = stats(LOC, PD1_STRUCT, s)
    rows.append((d, len(s), st))
rows.sort(key=lambda r: -r[2]["id_aln"])
print(f"  all 1,981 both-pass binders vs PD-1 STRUCT, local alignment")
print(f"  best id_aln  : {rows[0][2]['id_aln']:.3f}  ({rows[0][0]}, "
      f"{rows[0][2]['identical']}/{rows[0][2]['aligned']} over "
      f"{rows[0][2]['aligned']} aligned residues)")
byshort = sorted(rows, key=lambda r: -r[2]["id_short"])
print(f"  best id_short: {byshort[0][2]['id_short']:.3f}  ({byshort[0][0]})")
import statistics as st_
print(f"  id_aln   median {st_.median(r[2]['id_aln'] for r in rows):.3f}   "
      f"mean {st_.mean(r[2]['id_aln'] for r in rows):.3f}   "
      f"max {max(r[2]['id_aln'] for r in rows):.3f}")
print(f"  id_short median {st_.median(r[2]['id_short'] for r in rows):.3f}   "
      f"max {max(r[2]['id_short'] for r in rows):.3f}")
print(f"  aligned length median {st_.median(r[2]['aligned'] for r in rows):.0f} "
      f"residues")
print(f"  designs with id_aln >= 0.30 : "
      f"{sum(1 for r in rows if r[2]['id_aln'] >= 0.30)}")
print(f"  designs with id_aln >= 0.25 : "
      f"{sum(1 for r in rows if r[2]['id_aln'] >= 0.25)}")
print(f"  designs with id_short >= 0.20: "
      f"{sum(1 for r in rows if r[2]['id_short'] >= 0.20)}")
print(f"\n  top 10 by id_aln:")
print(f"  {'design':34s} {'L':>4s} {'id_aln':>7s} {'id_short':>9s} {'aligned':>8s}")
for d, L, s in rows[:10]:
    print(f"  {d:34s} {L:4d} {s['id_aln']:7.3f} {s['id_short']:9.3f} {s['aligned']:8d}")

print(f"\n  the four candidates vs PD-1:")
print(f"  {'candidate':34s} {'ref':7s} {'id_aln':>7s} {'id_short':>9s} "
      f"{'aligned':>8s} {'global id_aln':>14s}")
cand_pd1 = {}
for k, v in CAND.items():
    for lab, R in (("STRUCT", PD1_STRUCT), ("DEPOS", PD1_DEPOS)):
        L = stats(LOC, R, v); G = stats(GLO, R, v)
        cand_pd1[f"{k.strip()}|{lab}"] = dict(local=L, global_=G)
        print(f"  {k.strip():34s} {lab:7s} {L['id_aln']:7.3f} {L['id_short']:9.3f} "
              f"{L['aligned']:8d} {G['id_aln']:14.3f}")

json.dump(dict(pd1_struct_len=len(PD1_STRUCT), pd1_depos_len=len(PD1_DEPOS),
               pairwise=pw, candidates_vs_pd1=cand_pd1,
               scan=dict(best_id_aln=rows[0][2]["id_aln"], best_id_aln_design=rows[0][0],
                         best_id_short=byshort[0][2]["id_short"],
                         best_id_short_design=byshort[0][0],
                         median_id_aln=st_.median(r[2]["id_aln"] for r in rows),
                         n_ge_30=sum(1 for r in rows if r[2]["id_aln"] >= 0.30),
                         n_ge_25=sum(1 for r in rows if r[2]["id_aln"] >= 0.25))),
          open(f"{P5}/work/seqdiv/pd1_and_pairs.json", "w"), indent=1)
with open(f"{P5}/work/seqdiv/pd1_identity_all.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["design_id", "binder_length", "identical", "aligned_columns",
                "id_aln", "id_short", "cov_pd1", "cov_binder", "sw_score"])
    for d, L, s in rows:
        w.writerow([d, L, s["identical"], s["aligned"], round(s["id_aln"], 4),
                    round(s["id_short"], 4), round(s["cov_1"], 4),
                    round(s["cov_2"], 4), s["score"]])
print(f"\nwrote pd1_and_pairs.json and pd1_identity_all.csv")
