#!/usr/bin/env python
"""Cluster counts for all 9,900, beside the 1,981 both-pass run, plus cluster-size shape
and the per-cell / per-guidance breakdown at the primary setting."""
import csv, json, os, statistics as st
P5 = "/path/to/PROJECT5"
IDS = ("0.9", "0.7", "0.5", "0.3")
SETS = (("0", "0.8"), ("0", "0.5"), ("1", "0.8"))

def read(d, m, c, i):
    f = f"{P5}/work/{d}/clu/m{m}c{c}_id{i}_cluster.tsv"
    mem = {}
    with open(f) as fh:
        for ln in fh:
            r, v = ln.rstrip("\n").split("\t")
            mem.setdefault(r, []).append(v)
    return mem

out = {"n_designs": {"all9900": 9900, "bothpass": 1981},
       "fold_reference": {"generated_9900": 561, "bothpass_1981": 193},
       "counts": {}, "sizes": {}}
for m, c in SETS:
    for i in IDS:
        k = f"covmode{m}_c{c}_id{i}"
        a = read("seqdiv9900", m, c, i)
        b = read("seqdiv", m, c, i)
        out["counts"][k] = {"all9900": len(a), "bothpass1981": len(b)}
        if (m, c) == ("0", "0.8"):
            s = sorted((len(v) for v in a.values()), reverse=True)
            out["sizes"][k] = {"max": s[0], "top10": s[:10],
                               "singletons": sum(1 for x in s if x == 1),
                               "median": st.median(s), "mean": 9900 / len(s)}
json.dump(out, open(f"{P5}/work/seqdiv9900/cluster_counts.json", "w"), indent=1)

print(f"{'min-seq-id':>11s} | {'cov0 c0.8':>19s} | {'cov0 c0.5':>19s} | {'cov1 c0.8':>19s}")
print(f"{'':>11s} | {'9900':>9s} {'1981':>9s} | {'9900':>9s} {'1981':>9s} | {'9900':>9s} {'1981':>9s}")
for i in IDS:
    row = f"{float(i)*100:10.0f}% |"
    for m, c in SETS:
        k = f"covmode{m}_c{c}_id{i}"
        row += f" {out['counts'][k]['all9900']:9d} {out['counts'][k]['bothpass1981']:9d} |"
    print(row)
print("\nprimary setting (cov-mode 0, c 0.8) cluster-size shape, 9900:")
for i in IDS:
    s = out["sizes"][f"covmode0_c0.8_id{i}"]
    print(f"  id {i}: largest {s['max']:4d}  top10 {s['top10']}  singletons {s['singletons']:5d}"
          f"  mean {s['mean']:.2f}")
