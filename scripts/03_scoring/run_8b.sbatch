#!/bin/bash
#SBATCH --job-name=af2_8b
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --array=0-3
#SBATCH --output=${PROJECT_ROOT}/logs/8b/8b_%A_%a.out
#SBATCH --error=${PROJECT_ROOT}/logs/8b/8b_%A_%a.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
WEIGHTS=${COLABFOLD_WEIGHTS}
K=$SLURM_ARRAY_TASK_ID
IN=$P5/work/8b/shards/$K
OUT=$P5/runs/8b/shard$K

echo "=== node/GPU (must be A100 cc 8.0) ==="; hostname
nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader
mkdir -p $OUT
# Precomputed features: target templated from 4zqk_A, binder mk_mock_template
# (mask asserted 0 for all 1524 at build time). batch.py loads these and never
# calls get_msa_and_templates, so no hhsearch and no network at run time.
for f in $IN/*.a3m; do
    j=$(basename $f .a3m)
    cp $P5/work/8b/pickles_8b/$j.pickle $OUT/
done
echo "=== shard $K: $(ls $IN/*.a3m | wc -l) designs, $(ls $OUT/*.pickle | wc -l) pickles ==="

nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 15 \
    > $P5/logs/8b/gpu_8b_$K.csv 2>/dev/null &
SMI=$!
trap "kill $SMI 2>/dev/null || true" EXIT

$CF/bin/colabfold_batch \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --num-recycle 3 \
    --data $WEIGHTS \
    --sort-queries-by length \
    --host-url http://127.0.0.1:1 \
    --overwrite-existing-results \
    $IN $OUT
echo "=== shard $K done, exit 0 ==="
