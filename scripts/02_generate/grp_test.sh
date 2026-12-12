#!/bin/bash
# Group-1 (C_CRDGRP) vs group-0 (C_CRD) comparison: 20 designs each, SAME seed,
# same contig, generation + AF3 scoring in one job so the daemon stays warm.
set -u
P5=${PROJECT_ROOT}
REPO=$P5/RFD4-Proteina
cd "$REPO"
export PATH="$HOME/.local/bin:$PATH"
source "$REPO/.venv/bin/activate"
set -a; source "$REPO/scripts/load_local_env.sh" >/dev/null 2>&1; set +a
export DATA_PATH="$REPO/data_path" HF_HOME="$REPO/hf_home"
SEED=20261130

for V in grp1:binder_pdl1 grp0:binder_pdl1_ccrd; do
    TAG=${V%%:*}; SPEC=${V##*:}
    OUT=$P5/runs/grptest_$TAG
    LOG=$P5/logs/grptest_$TAG.log
    GPU=$P5/logs/grptest_$TAG.gpu.csv
    rm -rf "$OUT"
    echo "### $TAG  spec=$SPEC  seed=$SEED -> $OUT"
    nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu \
               --format=csv,noheader -l 2 > "$GPU" 2>/dev/null &
    SMI=$!
    /usr/bin/time -v rfd4-generate \
        inputs=$P5/inputs/${SPEC}.yaml \
        num_replicates=20 \
        batch_size=20 \
        seed=$SEED \
        recycle_strategy=medium/front_loaded \
        metrics_tags='[ppi_refolding,hotspot_conditioning]' \
        metrics/refolding_oracles=af3 \
        delete_failing_pre_oracle=false \
        compress_outputs=false \
        out_dir=$OUT \
        compile_lengths=null > "$LOG" 2>&1
    echo "$TAG exit=$?"
    kill $SMI 2>/dev/null
done
echo GRPTEST_DONE
