#!/bin/bash
# (a) B2 (a Job 7 child, not one of the 9,900) + the two PD-1 chain B structures as
#     POSITIVE CONTROLS, same settings as the main search.
# (b) the main search repeated against the crystal target alone, with the alignment path
#     and the superposition matrix emitted, so the TM-score can be RECOMPUTED
#     independently of foldseek's own number.
set -euo pipefail
P5=${PROJECT_ROOT}
SCR="${1:?}"; FS=$P5/tools/foldseek/bin/foldseek; OUT=$P5/work/fsearch
COMMON=(--alignment-type 1 --cov-mode 0 --min-seq-id 0.0 --tmscore-threshold 0.0
        --exhaustive-search 1 -e 100000 --max-seqs 10000 --threads 8 -v 3)
mkdir -p "$SCR/fsx" "$SCR/fsy"
"$FS" easy-search "$OUT/extra" "$OUT/target" "$OUT/pd1_tm_extra.m8" "$SCR/fsx" \
    "${COMMON[@]}" --format-output "query,target,qlen,tlen,alnlen,qtmscore,ttmscore,alntmscore,rmsd,lddt,fident,nident,evalue,prob"
echo "EXTRA rows: $(wc -l < "$OUT/pd1_tm_extra.m8")"
"$FS" easy-search "$P5/work/7c/chains_pdb" "$OUT/target/pd1_4zqk_B.pdb" \
    "$OUT/pd1_tm_aln.m8" "$SCR/fsy" "${COMMON[@]}" \
    --format-output "query,target,qlen,tlen,qstart,qend,tstart,tend,cigar,ttmscore,qtmscore,rmsd,u,t"
echo "ALN rows: $(wc -l < "$OUT/pd1_tm_aln.m8")"
echo ALLDONE
