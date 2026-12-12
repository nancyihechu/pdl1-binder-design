#!/bin/bash
#SBATCH --job-name=af2_8bres
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=${PROJECT_ROOT}/logs/8b/8bres_%A_%a.out
#SBATCH --error=${PROJECT_ROOT}/logs/8b/8bres_%A_%a.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
WEIGHTS=${COLABFOLD_WEIGHTS}
K=${SHARD:-$SLURM_ARRAY_TASK_ID}
IN=$P5/work/8b/shards/$K
OUT=$P5/runs/8b/shard$K

hostname; nvidia-smi --query-gpu=name,compute_cap --format=csv,noheader
# pickles are already staged from the first attempt; restage any that are missing
for f in $IN/*.a3m; do
    j=$(basename $f .a3m)
    [ -f $OUT/$j.pickle ] || cp $P5/work/8b/pickles_8b/$j.pickle $OUT/
done
echo "=== shard $K: $(ls $IN/*.a3m | wc -l) designs, $(ls $OUT/*.done.txt 2>/dev/null | wc -l) already done ==="

nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 15 \
    > $P5/logs/8b/gpu_8bres_$K.csv 2>/dev/null &
SMI=$!
trap "kill $SMI 2>/dev/null || true" EXIT

# NOTE: --overwrite-existing-results is DELIBERATELY ABSENT.
# keep_existing_results = not overwrite, so colabfold skips any design that already
# has <jobname>.done.txt. Passing the flag here would redo the whole shard.
$CF/bin/colabfold_batch \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --num-recycle 3 \
    --data $WEIGHTS \
    --sort-queries-by length \
    --host-url http://127.0.0.1:1 \
    $IN $OUT
echo "=== shard $K resumed to completion, exit 0 ==="
