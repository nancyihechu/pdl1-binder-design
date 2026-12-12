#!/usr/bin/env python
"""Run the free geometric checks over a chunk of generated CIFs.
Reads  <tsv>  lines: key<TAB>guidance<TAB>cif_path
Writes <out>  one JSON object per line.
"""
import sys, json
sys.path.insert(0, "")
from geom_worker import geom

tsv, out = sys.argv[1], sys.argv[2]
with open(tsv) as fh, open(out, "w") as o:
    for line in fh:
        key, guidance, cif = line.rstrip("\n").split("\t")
        try:
            r = geom(cif, guidance)
        except Exception as e:
            r = {"geom_ok": 0, "geom_error": f"{type(e).__name__}: {e}"}
        r["_key"] = key
        o.write(json.dumps(r) + "\n")
        o.flush()
