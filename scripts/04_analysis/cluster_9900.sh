#!/bin/bash
# Identical MMseqs2 invocation to the 1,981 run (work/seqdiv/cluster.sh), on all 9,900.
# Same binary, same -s 7.5 at EVERY threshold, same cluster/alignment modes, same
# three coverage settings, so the two campaigns' curves are comparable point for point.
set -euo pipefail
P5=${PROJECT_ROOT}
SCR="${1:?scratch}"
MM=${MMSEQS_BIN}
IN=$P5/work/seqdiv9900/all9900_binders.fasta
OUT=$P5/work/seqdiv9900/clu
TMP=$SCR/mm9900
mkdir -p "$OUT" "$TMP"
"$MM" version
for cov in "0:0.8" "0:0.5" "1:0.8"; do
  M=${cov%%:*}; C=${cov##*:}
  for ID in 0.9 0.7 0.5 0.3; do
    echo "=== cov-mode $M  -c $C  --min-seq-id $ID ==="
    "$MM" easy-cluster "$IN" "$OUT/m${M}c${C}_id${ID}" "$TMP" \
        --min-seq-id "$ID" -c "$C" --cov-mode "$M" \
        -s 7.5 --cluster-mode 0 --cluster-reassign 1 --alignment-mode 3 \
        --threads 8 -v 1
    echo "clusters: $(cut -f1 "$OUT/m${M}c${C}_id${ID}_cluster.tsv" | sort -u | wc -l)"
  done
done
echo ALLDONE
