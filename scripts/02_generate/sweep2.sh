#!/bin/bash
# Batch-size sweep. One rfd4-generate run per batch size, num_replicates = 2*B so the
# run covers exactly two full batches; the progress bar's own elapsed time excludes
# startup/model-load, which is what we want for seconds-per-design.
# Usage: sweep.sh <spec-name> <batch sizes...>
set -u
P5=${PROJECT_ROOT}
REPO=$P5/RFD4-Proteina
SPEC=$1; shift
cd "$REPO"
export HF_HOME="$REPO/hf_home" DATA_PATH="$REPO/data_path" PATH="$HOME/.local/bin:$PATH"
source "$REPO/.venv/bin/activate"

for B in "$@"; do
    N=${NREP_MULT:-2}; N=$((N*B))
    OUT=$P5/runs/bench/${SPEC}_b${B}
    LOG=$P5/logs/bench/${SPEC}_b${B}.log
    GPU=$P5/logs/bench/${SPEC}_b${B}.gpu.csv
    rm -rf "$OUT"
    echo "### $SPEC batch_size=$B num_replicates=$N -> $OUT"
    nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu \
               --format=csv,noheader -l 1 > "$GPU" 2>/dev/null &
    SMI=$!
    SECONDS=0
    /usr/bin/time -v rfd4-generate \
        inputs=$P5/work/bench/${SPEC}.yaml \
        num_replicates=$N \
        batch_size=$B \
        recycle_strategy=medium/front_loaded \
        out_dir=$OUT \
        compile_lengths=null \
        '~metrics' > "$LOG" 2>&1
    RC=$?
    echo "exit=$RC wall=${SECONDS}s" | tee -a "$LOG"
    kill $SMI 2>/dev/null
    wait $SMI 2>/dev/null
done
