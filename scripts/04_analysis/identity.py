#!/usr/bin/env python
"""Global sequence identity: three candidate binders vs PD-1 (4ZQK chain B), and vs
each other.  Plus a MEASURED chance baseline from composition-preserving shuffles,
so the numbers can be read in context.

Nothing is recomputed that a file already holds: candidate sequences come from
work/physics/sets_physics.csv (B1, B3) and work/job7/children_scored.csv (B2),
PD-1 from downloads/4zqk/4zqk.cif via the same extraction Phase 14 used.
"""
import csv, json, re, random
from Bio import Align
from Bio.Align import substitution_matrices

P5 = "/path/to/PROJECT5"
csv.field_size_limit(10**7)

B1 = "pdl1_50_70_spread_11_job2"
B3 = "pdl1_71_95_spread_124_job0"
B2_SUB = "spread_8_job1_generated_rep10"   # the rep10 child of pdl1_96_120_spread_8_job1

# ---------- candidate sequences, read not retyped ----------
seqs, src = {}, {}
with open(f"{P5}/work/physics/sets_physics.csv") as fh:
    for r in csv.DictReader(fh):
        if r["design_id"] == B1 and B1 not in seqs:
            seqs["B1"], src["B1"] = r["binder_seq"], f"sets_physics.csv set {r['set']}"
        if r["design_id"] == B3 and B3 not in seqs:
            seqs["B3"], src["B3"] = r["binder_seq"], f"sets_physics.csv set {r['set']}"
hit = []
with open(f"{P5}/work/job7/children_scored.csv") as fh:
    for r in csv.DictReader(fh):
        if B2_SUB in r["child_id"]:
            hit.append(r)
assert len(hit) == 1, [h["child_id"] for h in hit]
seqs["B2"], src["B2"] = hit[0]["binder_seq"], "job7/children_scored.csv " + hit[0]["child_id"]
ids = {"B1": B1, "B2": hit[0]["child_id"], "B3": B3}
for k in ("B1", "B2", "B3"):
    assert k in seqs and seqs[k], k

# ---------- PD-1, both versions: the SAME extraction Phase 14 used ----------
mod = json.load(open(f"{P5}/work/physics/ref4zqk.json"))["binder_seq"].strip().upper()
txt = open(f"{P5}/downloads/4zqk/4zqk.cif").read()
m = re.search(r"_entity_poly\.pdbx_seq_one_letter_code\s", txt)
dep = None
for c in re.findall(r";\s*([A-Z\s]+?)\s*;", txt[m.start():m.start() + 4000]):
    c2 = re.sub(r"\s", "", c)
    if "NPPTFSPALL" in c2:
        dep = c2
assert dep and mod, "PD-1 reference missing"
pd1 = {"STRUCT_106": mod, "DEPOS_118": dep}

# ---------- aligners ----------
BL = substitution_matrices.load("BLOSUM62")
def mk(mode):
    a = Align.PairwiseAligner()
    a.mode = mode; a.substitution_matrix = BL
    a.open_gap_score = -11.0; a.extend_gap_score = -1.0
    return a
GL, LO = mk("global"), mk("local")

def ident(a, b, aligner):
    aln = aligner.align(a, b)[0]
    x, y = str(aln[0]), str(aln[1])
    ncol = len(x)
    same = sum(1 for p, q in zip(x, y) if p == q and p != "-")
    cols = sum(1 for p, q in zip(x, y) if p != "-" and q != "-")
    return dict(identities=same, aln_len=ncol, aligned_cols=cols,
                id_over_alnlen=same / ncol,
                id_over_alignedcols=same / cols if cols else 0.0,
                id_over_shorter=same / min(len(a), len(b)))

# ---------- chance baseline, MEASURED ----------
def chance(a, b, n=1000, seed=20261208):
    rng = random.Random(seed)
    la, lb = list(a), list(b)
    v = []
    for _ in range(n):
        rng.shuffle(lb)
        v.append(ident(a, "".join(lb), GL)["id_over_alnlen"])
    v.sort()
    return dict(n=n, mean=sum(v) / n, p50=v[n // 2], p95=v[int(.95 * n)], max=v[-1],
                min=v[0], len_a=len(a), len_b=len(b))

out = {"method": {
    "aligner": "Biopython PairwiseAligner, BLOSUM62, gap open -11 extend -1",
    "global": "Needleman-Wunsch (mode=global), end gaps penalised like internal gaps",
    "local": "Smith-Waterman (mode=local), reported alongside for contrast",
    "identity_denominators": "id_over_alnlen = identities / total alignment columns incl. gaps (THE headline global number); id_over_alignedcols = identities / columns where both have a residue; id_over_shorter = identities / length of shorter sequence",
    "chance_baseline": "1000 composition-preserving shuffles of the second sequence, same global aligner, seed 20261208",
}, "sequences": {k: {"design_id": ids[k], "length": len(seqs[k]), "source": src[k], "seq": seqs[k]} for k in ids},
    "pd1": {k: {"length": len(v), "seq": v} for k, v in pd1.items()}}

# PD-1 STRUCT vs DEPOS consistency (Phase 14 recorded 106/106)
out["pd1_self"] = ident(mod, dep, LO)

out["vs_pd1"], out["vs_pd1_chance"] = {}, {}
for k in ("B1", "B2", "B3"):
    for ref, rs in pd1.items():
        out["vs_pd1"][f"{k}|{ref}"] = {"global": ident(seqs[k], rs, GL),
                                       "local": ident(seqs[k], rs, LO)}
    out["vs_pd1_chance"][k] = chance(seqs[k], pd1["STRUCT_106"])

out["pairwise"], out["pairwise_chance"] = {}, {}
for i, a in enumerate(("B1", "B2", "B3")):
    for b in ("B1", "B2", "B3")[i + 1:]:
        out["pairwise"][f"{a}|{b}"] = {"global": ident(seqs[a], seqs[b], GL),
                                       "local": ident(seqs[a], seqs[b], LO)}
        out["pairwise_chance"][f"{a}|{b}"] = chance(seqs[a], seqs[b])

json.dump(out, open(f"{P5}/work/pd1id/identity.json", "w"), indent=1)
print("wrote work/pd1id/identity.json")
for k in ("B1", "B2", "B3"):
    print(f"{k} = {ids[k]}  L={len(seqs[k])}")
print("PD-1 STRUCT", len(mod), "DEPOS", len(dep),
      "| self-align identities", out["pd1_self"]["identities"], "/", out["pd1_self"]["aligned_cols"])
