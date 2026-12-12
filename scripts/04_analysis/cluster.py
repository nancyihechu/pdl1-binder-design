#!/usr/bin/env python
"""Unique-fold counting via the REPO'S OWN clustering function (diversity_foldseek),
not a reimplementation: easy-cluster --alignment-type 1 --cov-mode 0 --min-seq-id 0.0
--tmscore-threshold 0.5 (the repo's defaults; TM 0.5 is the conventional same-fold line).
"""
import sys, os, json, glob
sys.path.insert(0,os.path.expanduser("/path/to/PROJECT5/RFD4-Proteina/src"))
from rfproteina.inference_utils.foldseek import diversity_foldseek

def cluster(paths, threads=8):
    if not paths: return {}
    ids=diversity_foldseek(paths, tm_threshold=0.5, alignment_type=1, min_seq_id=0.0,
                           timeout=7200, threads=threads)
    if ids is None: raise RuntimeError("diversity_foldseek returned None (foldseek failure)")
    return dict(zip([os.path.basename(p)[:-4] for p in paths], ids))

if __name__=="__main__":
    spec=json.load(open(sys.argv[1]))   # {"group": [paths...]}
    out={}
    for g,paths in spec.items():
        m=cluster(paths)
        out[g]={"n":len(paths),"n_clusters":len(set(m.values())),"map":m}
        print(f"{g:28} n={len(paths):5}  unique folds={out[g]['n_clusters']:5}",flush=True)
    json.dump(out,open(sys.argv[2],"w"))
