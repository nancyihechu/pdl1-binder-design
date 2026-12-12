#!/bin/bash
#SBATCH --job-name=af2_child
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-3
#SBATCH --requeue
#SBATCH --output=${PROJECT_ROOT}/logs/postmaint/child_%A_%a.out
#SBATCH --error=${PROJECT_ROOT}/logs/postmaint/child_%A_%a.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
WEIGHTS=${COLABFOLD_WEIGHTS}
TAG=${TAG:?set TAG=job4af2 or job6af2}
K=$SLURM_ARRAY_TASK_ID
IN=$P5/work/${TAG}/shards/$K
OUT=$P5/runs/${TAG}/shard$K

hostname; nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader
mkdir -p $OUT
for f in $IN/*.a3m; do
    j=$(basename $f .a3m)
    [ -f $OUT/$j.pickle ] || cp $P5/work/${TAG}/pickles/$j.pickle $OUT/
done
echo "=== shard $K: $(ls $IN/*.a3m | wc -l) designs, $(ls $OUT/*.done.txt 2>/dev/null | wc -l) already done ==="

nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 30 \
    > $P5/logs/postmaint/gpu_child_${TAG}_$K.csv 2>/dev/null &
SMI=$!
trap "kill $SMI 2>/dev/null || true" EXIT

# --num-models 1: dl_binder_design's af2_initial_guess runs ONE forward pass
# (model_name="model_1_ptm", single model_runner.apply), so the literature filter
# thresholds were calibrated on a single model, not a best-of-5 ranking.
# --overwrite-existing-results DELIBERATELY ABSENT so a requeue resumes:
# keep_existing_results = not overwrite, and each design writes <jobname>.done.txt.
$CF/bin/colabfold_batch \
    --model-type alphafold2_multimer_v3 \
    --num-models 1 \
    --num-recycle 3 \
    --data $WEIGHTS \
    --sort-queries-by length \
    --host-url http://127.0.0.1:1 \
    $IN $OUT
echo "=== shard $K done, exit 0 ==="
