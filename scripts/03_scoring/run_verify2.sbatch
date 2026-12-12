#!/bin/bash
#SBATCH --job-name=af2_8bver
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=${PROJECT_ROOT}/logs/8b/verify2_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/8b/verify2_%j.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
WEIGHTS=${COLABFOLD_WEIGHTS}
OUT=$P5/runs/8b_verify2

echo "=== node/GPU (must be A100 cc 8.0 - see 7B V100 failure) ==="; hostname
nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader

rm -rf $OUT; mkdir -p $OUT
# ColabFold loads <result_dir>/<jobname>.pickle and skips get_msa_and_templates entirely:
# target templated from 4zqk_A, binder = mk_mock_template (mask asserted 0 at build time).
cp $P5/work/8b/pickles/*.pickle $OUT/
echo "=== staged pickles: $(ls $OUT/*.pickle | wc -l) ==="

nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 5 \
    > $P5/logs/8b/gpu_verify2.csv 2>/dev/null &
SMI=$!
trap "kill $SMI 2>/dev/null || true" EXIT

# No --templates / --custom-template-path: features come from the pickle, so no hhsearch
# and no possible network call. --host-url is unroutable as the loud-failure safeguard.
$CF/bin/colabfold_batch \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --num-recycle 3 \
    --data $WEIGHTS \
    --sort-queries-by length \
    --host-url http://127.0.0.1:1 \
    --overwrite-existing-results \
    $P5/work/8b/a3m_verify $OUT
echo "=== colabfold exit 0 ==="
