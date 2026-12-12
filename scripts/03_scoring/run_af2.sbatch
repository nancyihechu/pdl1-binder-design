#!/bin/bash
#SBATCH --job-name=j3_af2
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=${PROJECT_ROOT}/logs/job3/af2_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/job3/af2_%j.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
WEIGHTS=${COLABFOLD_WEIGHTS}
IN=$P5/work/job3/a3m
OUT=$P5/runs/job3/af2_reseed
hostname; nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader
mkdir -p $OUT
for f in $IN/*.a3m; do j=$(basename $f .a3m); [ -f $OUT/$j.pickle ] || cp $P5/work/job3/pickles/$j.pickle $OUT/; done
echo "=== $(ls $IN/*.a3m|wc -l) designs, $(ls $OUT/*.done.txt 2>/dev/null|wc -l) already done ==="
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 15 \
    > $P5/logs/job3/gpu_af2.csv 2>/dev/null & SMI=$!
trap "kill $SMI 2>/dev/null || true" EXIT
# --random-seed 1: the original run used ColabFold's default seed 0, so this is an
# INDEPENDENT draw of the same model on the same features. Same pickle route, same
# thresholds, model_1, 3 recycles. No --overwrite-existing-results so it resumes.
$CF/bin/colabfold_batch \
    --model-type alphafold2_multimer_v3 --num-models 1 --num-recycle 3 \
    --random-seed 1 \
    --data $WEIGHTS --sort-queries-by length \
    --host-url http://127.0.0.1:1 \
    $IN $OUT
echo "=== job3 AF2 re-score done, exit 0 ==="
