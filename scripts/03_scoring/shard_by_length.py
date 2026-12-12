#!/usr/bin/env python
"""Shard a3m inputs by TOTAL sequence length into N buckets.
Length-sharding (not random) because 8A measured ~50 s of JIT compile per new length
against 2-4 s per model prediction, so compile cost is driven by how many distinct
lengths a task sees."""
import sys, os, glob, shutil
a3m, outroot, N = sys.argv[1], sys.argv[2], int(sys.argv[3])
items = []
for p in sorted(glob.glob(f"{a3m}/*.a3m")):
    hdr = open(p).readline().strip()          # "#115,70\t1,1"
    tot = sum(int(x) for x in hdr.lstrip("#").split("\t")[0].split(","))
    items.append((tot, p))
items.sort()
for k in range(N):
    d = f"{outroot}/{k}"; os.makedirs(d, exist_ok=True)
    for p in [p for i, (t, p) in enumerate(items) if i * N // len(items) == k]:
        shutil.copy(p, d)
for k in range(N):
    fs = glob.glob(f"{outroot}/{k}/*.a3m")
    ls = [sum(int(x) for x in open(f).readline().strip().lstrip("#").split("\t")[0].split(",")) for f in fs]
    print(f"shard {k}: {len(fs)} designs, total length {min(ls)}-{max(ls)}")
