#!/bin/bash
#SBATCH --job-name=af2_8adef
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=${PROJECT_ROOT}/logs/8a/af2_8a_def_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/8a/af2_8a_def_%j.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
WEIGHTS=${COLABFOLD_WEIGHTS}

echo "=== node/GPU ==="; hostname
nvidia-smi --query-gpu=name,compute_cap,memory.total,driver_version --format=csv,noheader
echo "=== versions ==="
$CF/bin/python -c "import jax; print('jax', jax.__version__)"
$CF/bin/pip list 2>/dev/null | grep -iE "^(colabfold|alphafold-colabfold|jaxlib) "

# GPU sampler (peak memory + utilisation)
nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 2 \
    > $P5/logs/8a/gpu_8a_default.csv 2>/dev/null &
SMI=$!
trap 'kill $SMI 2>/dev/null || true' EXIT

OUT=$P5/runs/8a_af2_cost_default
mkdir -p $OUT
echo "=== START $(date '+%H:%M:%S') ==="
/usr/bin/time -v $CF/bin/colabfold_batch \
    --msa-mode single_sequence \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --recycle-early-stop-tolerance 0.5 \
    --data $WEIGHTS \
    --sort-queries-by length \
    --overwrite-existing-results \
    $P5/work/8a/designs.fasta \
    $OUT
echo "=== END $(date '+%H:%M:%S') ==="
kill $SMI 2>/dev/null || true
echo "=== peak GPU ==="
awk -F, '{gsub(/ MiB/,"",$2); if($2+0>m) m=$2+0} END {print "peak_gpu_mem_MiB="m}' $P5/logs/8a/gpu_8a_default.csv
awk -F, '{gsub(/ %/,"",$3); if($3+0>u) u=$3+0} END {print "peak_gpu_util_pct="u}' $P5/logs/8a/gpu_8a_default.csv
