#!/usr/bin/env python
"""Which replicate goes in the movie, and which design is 'best' -- both decided by a
stated rule, not by eye.

Representative replicate: for each of the three measurements rank that system's three
replicates by how far their last-20-ns mean sits from the system's mean of means; the
replicate with the smallest rank sum is the most representative one.
"""
import json
P5 = "/path/to/PROJECT5"
st = json.load(open(f"{P5}/work/md/analysis/csv/stats.json"))
out = {}
for s in ("4zqk", "spread11", "c8_rep10"):
    rs = {r: 0 for r in (1, 2, 3)}
    detail = {}
    for k in ("com", "bsa", "rmsd"):
        d = st[k][s]
        dev = sorted(((abs(p["mean"] - d["mean_of_means"]), p["rep"]) for p in
                      d["per_replicate"]))
        detail[k] = [{"rep": r, "dev_from_mean": round(v, 4), "rank": i + 1}
                     for i, (v, r) in enumerate(dev)]
        for i, (_, r) in enumerate(dev):
            rs[r] += i + 1
    best = min(rs, key=lambda r: rs[r])
    out[s] = dict(rank_sums=rs, chosen_replicate=best, detail=detail,
                  tie=sum(v == rs[best] for v in rs.values()) > 1)
json.dump(out, open(f"{P5}/work/md/analysis/csv/rep_choice.json", "w"), indent=1)
for s, v in out.items():
    print(f"{s:9s} rank sums {v['rank_sums']} -> replicate {v['chosen_replicate']}"
          f"   tie={v['tie']}")
