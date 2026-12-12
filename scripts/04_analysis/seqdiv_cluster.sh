#!/bin/bash
# Phase 14: MMseqs2 sequence clustering of the 1,981 both-pass binders.
# MMseqs2 18.8cc5c, the cluster's own `mmseqs2/v18-8cc5c` module.  The module's
# modulefile only prepends PATH, so the binary is addressed directly.
# Purely local: easy-cluster touches no database and no network.
set -euo pipefail
P5=${PROJECT_ROOT}
MM=${MMSEQS_BIN}
IN=$P5/work/seqdiv/bothpass_binders.fasta
OUT=$P5/work/seqdiv/clu
TMP=${TMPDIR:-/tmp}/mmseqs_tmp_$$
mkdir -p "$OUT"
for cov in "0:0.8" "0:0.5" "1:0.8"; do
  M=${cov%%:*} ; C=${cov##*:}
  for ID in 0.9 0.7 0.5 0.3; do
    tag="m${M}c${C}_id${ID}"
    rm -rf "$TMP" ; mkdir -p "$TMP"
    "$MM" easy-cluster "$IN" "$OUT/$tag" "$TMP" \
        --min-seq-id "$ID" -c "$C" --cov-mode "$M" \
        -s 7.5 --cluster-mode 0 --cluster-reassign 1 --alignment-mode 3 \
        --threads 8 -v 1 > "$OUT/$tag.log" 2>&1
    n=$(cut -f1 "$OUT/${tag}_cluster.tsv" | sort -u | wc -l)
    m=$(wc -l < "$OUT/${tag}_cluster.tsv")
    printf "cov-mode %s  -c %s  min-seq-id %s  ->  %5d clusters  (%d members)\n" \
           "$M" "$C" "$ID" "$n" "$m"
  done
done
rm -rf "$TMP"
