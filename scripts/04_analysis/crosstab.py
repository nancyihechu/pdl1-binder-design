#!/usr/bin/env python
"""Phase 14 step 2: sequence clusters (MMseqs2, 50 % identity) against the 193 fold
clusters (foldseek, TM 0.5) over the same 1,981 both-pass designs."""
import json, csv
from collections import defaultdict, Counter
P5 = "/path/to/PROJECT5"
folds = json.load(open(f"{P5}/work/seqdiv/folds.json"))
PRIMARY = "m0c0.8_id0.5"

def load(tag):
    rep = {}
    for ln in open(f"{P5}/work/seqdiv/clu/{tag}_cluster.tsv"):
        r, m = ln.rstrip("\n").split("\t")
        rep[m] = r
    return rep

out = {}
for tag in ("m0c0.8_id0.5", "m0c0.5_id0.3", "m0c0.8_id0.3"):
    rep = load(tag)
    assert set(rep) == set(folds), tag
    byfold = defaultdict(set)      # fold -> set of sequence-cluster reps
    byseq = defaultdict(set)       # sequence cluster -> set of folds
    foldn = Counter()
    for d, f in folds.items():
        byfold[f].add(rep[d]); byseq[rep[d]].add(f); foldn[f] += 1
    spanning = {k: sorted(v) for k, v in byseq.items() if len(v) > 1}
    percent = {f: len(s) for f, s in byfold.items()}
    big = max(foldn, key=lambda f: foldn[f])
    out[tag] = dict(seq_clusters=len({*rep.values()}), folds=len(byfold),
                    spanning=len(spanning),
                    seqclu_per_fold_min=min(percent.values()),
                    seqclu_per_fold_median=sorted(percent.values())[len(percent) // 2],
                    seqclu_per_fold_max=max(percent.values()),
                    biggest_fold=big, biggest_fold_designs=foldn[big],
                    biggest_fold_seqclusters=percent[big])
    if tag == PRIMARY:
        PR, BYF, BYS, FN, SPAN, PC = rep, byfold, byseq, foldn, spanning, percent

print(f"=== PRIMARY: MMseqs2 50 % identity, --cov-mode 0 -c 0.8  vs  193 folds ===")
print(f"sequence clusters over the 1,981 designs : {len({*PR.values()})}")
print(f"fold clusters over the same designs      : {len(BYF)}")
print(f"\n-- how many distinct SEQUENCE clusters fall inside ONE fold --")
v = sorted(PC.values())
print(f"   min {v[0]}   median {v[len(v)//2]}   mean {sum(v)/len(v):.1f}   max {v[-1]}")
print(f"   folds holding exactly 1 sequence cluster : "
      f"{sum(1 for x in v if x == 1)} of {len(v)}")
print(f"   folds holding >= 10                      : {sum(1 for x in v if x >= 10)}")
print(f"\n-- the largest fold --")
big = max(FN, key=lambda f: FN[f])
print(f"   fold {big}: {FN[big]} designs, holding {PC[big]} distinct sequence clusters")
print(f"   i.e. {PC[big]}/{FN[big]} = {100*PC[big]/FN[big]:.1f} % of its members are "
      f"their own sequence cluster")
print(f"\n   top 10 folds by size:")
print(f"   {'fold':>5s} {'designs':>8s} {'seq clusters':>13s} {'ratio':>7s}")
for f in sorted(FN, key=lambda f: -FN[f])[:10]:
    print(f"   {f:5d} {FN[f]:8d} {PC[f]:13d} {PC[f]/FN[f]:7.2f}")
print(f"\n-- does any SEQUENCE cluster span more than one fold? --")
print(f"   {len(SPAN)} of {len({*PR.values()})} sequence clusters span >1 fold")
if SPAN:
    print(f"   {'rep sequence cluster':34s} {'folds':>6s}  members")
    for k, fl in sorted(SPAN.items(), key=lambda kv: -len(kv[1]))[:12]:
        mem = [d for d in folds if PR[d] == k]
        print(f"   {k:34s} {len(fl):6d}  {len(mem)}  folds {fl}")

print(f"\n\n=== SENSITIVITY: the same cross-tab at 30 % identity ===")
for tag in ("m0c0.8_id0.3", "m0c0.5_id0.3"):
    o = out[tag]
    print(f"   {tag}: {o['seq_clusters']} seq clusters, "
          f"{o['spanning']} span >1 fold, "
          f"largest fold holds {o['biggest_fold_seqclusters']} of "
          f"{o['biggest_fold_designs']}")
json.dump(dict(primary=PRIMARY, per_setting=out,
               seqclusters_per_fold={str(k): v for k, v in PC.items()},
               fold_sizes={str(k): v for k, v in FN.items()},
               spanning={k: v for k, v in SPAN.items()}),
          open(f"{P5}/work/seqdiv/crosstab.json", "w"), indent=1)
with open(f"{P5}/work/seqdiv/fold_vs_seqcluster.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["fold_id", "n_designs", "n_sequence_clusters_id50",
                                    "sequence_clusters_per_design"])
    for f in sorted(FN, key=lambda f: -FN[f]):
        w.writerow([f, FN[f], PC[f], round(PC[f] / FN[f], 4)])
print(f"\nwrote crosstab.json and fold_vs_seqcluster.csv")
