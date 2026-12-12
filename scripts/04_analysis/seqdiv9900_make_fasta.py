#!/usr/bin/env python
"""All 9,900 campaign binder sequences as one FASTA, for the same MMseqs2 clustering
the 1,981 both-pass set got.

Sources, read not recomputed: work/8b/seqs8b.json (the 1,524 of the 5-model AF2 run)
and work/8c/seqs_remaining.json (the other 8,376).  Each value is
[target_seq, binder_seq].  Three assertions before anything is written:
  1. the two dicts are disjoint and their union is exactly 9,900;
  2. the target chain is byte-identical to the Phase 3 PD-L1 sequence in all 9,900;
  3. for every design that is also in the both-pass set, the binder string here equals
     the one in work/physics/bothpass_physics.csv -- 1,981 independent cross-checks.
"""
import csv, json
P5 = "/path/to/PROJECT5"
csv.field_size_limit(10**7)

PDL1 = ("AFTVTVPKDLYVVEYGSNMTIECKFPVEKQLDLAALIVYWEMEDKNIIQFVHGEEDLKVQHSSYRQRARLL"
        "KDQLSLGNAALQITDVKLQDAGVYRCMISYGGADYKRITVKVNA")
a = json.load(open(f"{P5}/work/8b/seqs8b.json"))
b = json.load(open(f"{P5}/work/8c/seqs_remaining.json"))
assert not (set(a) & set(b)), "8b and 8c overlap"
allseq = {**a, **b}
assert len(allseq) == 9900, len(allseq)
bad = [k for k, v in allseq.items() if v[0] != PDL1]
assert not bad, f"{len(bad)} designs whose target chain is not the Phase 3 PD-L1 sequence"

bp = {}
with open(f"{P5}/work/physics/bothpass_physics.csv") as fh:
    for r in csv.DictReader(fh):
        bp[r["design_id"]] = r["binder_seq"].strip().upper()
assert len(bp) == 1981, len(bp)
miss = [k for k in bp if k not in allseq]
diff = [k for k in bp if k in allseq and allseq[k][1].strip().upper() != bp[k]]
assert not miss and not diff, f"missing {len(miss)}, mismatched {len(diff)}"

out = f"{P5}/work/seqdiv9900/all9900_binders.fasta"
L = []
with open(out, "w") as fh:
    for k in sorted(allseq):
        s = allseq[k][1].strip().upper()
        assert s and set(s) <= set("ACDEFGHIKLMNPQRSTVWY"), (k, sorted(set(s)))
        fh.write(f">{k}\n{s}\n")
        L.append(len(s))
json.dump({"n": len(L), "len_min": min(L), "len_max": max(L),
           "len_median": sorted(L)[len(L)//2], "distinct_sequences": len(set(
               allseq[k][1].strip().upper() for k in allseq))},
          open(f"{P5}/work/seqdiv9900/fasta_meta.json", "w"), indent=1)
print(f"wrote {out}: {len(L)} sequences, lengths {min(L)}-{max(L)}, median {sorted(L)[len(L)//2]}")
print(f"distinct sequence strings: {len(set(allseq[k][1].strip().upper() for k in allseq))} of {len(L)}")
print("target chain byte-identical to Phase 3 PD-L1 in all 9900: True")
print(f"both-pass cross-check: {len(bp)} sequences matched exactly, 0 mismatches")
