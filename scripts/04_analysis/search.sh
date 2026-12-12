#!/bin/bash
# foldseek easy-search: all 9,900 DESIGNED binder coordinates (work/7c/chains_pdb,
# the same files every fold clustering in this project used) against PD-1 chain B.
# Alignment settings identical to the fold clustering (--alignment-type 1 TMalign,
# --cov-mode 0, --min-seq-id 0.0); --tmscore-threshold is left at 0.0 here, not 0.5,
# because the clustering used 0.5 to DECIDE and this search must REPORT the whole
# distribution.  --exhaustive-search 1 bypasses the prefilter so every one of the
# 9,900 x 2 pairs is aligned and nothing is silently dropped.
set -euo pipefail
P5=${PROJECT_ROOT}
SCR="${1:?scratch dir}"
FS=$P5/tools/foldseek/bin/foldseek
OUT=$P5/work/fsearch
mkdir -p "$SCR/fs_tmp" "$OUT"
"$FS" easy-search \
    "$P5/work/7c/chains_pdb" \
    "$OUT/target" \
    "$OUT/pd1_tm.m8" \
    "$SCR/fs_tmp" \
    --alignment-type 1 --cov-mode 0 --min-seq-id 0.0 --tmscore-threshold 0.0 \
    --exhaustive-search 1 -e 100000 --max-seqs 10000 --threads 8 \
    --format-output "query,target,qlen,tlen,alnlen,qtmscore,ttmscore,alntmscore,rmsd,lddt,fident,nident,evalue,prob" \
    -v 3
echo "EXIT 0  rows: $(wc -l < "$OUT/pd1_tm.m8")"
