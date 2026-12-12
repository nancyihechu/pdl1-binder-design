#!/bin/bash
#SBATCH --job-name=af2_tmplchk
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=${PROJECT_ROOT}/logs/8b/verify_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/8b/verify_%j.err
set -euo pipefail
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
T=$P5/tools
export PATH="$T/hhsuite/bin:$T/kalign/bin:$PATH"
export LD_LIBRARY_PATH="$T/kalign/lib64:${LD_LIBRARY_PATH:-}"

hostname; nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader
echo "hhsearch: $(command -v hhsearch)"; echo "kalign:   $(command -v kalign)"

# template dir is COPIED so colabfold's in-place pdb70 build cannot touch the master copy
TD=$P5/work/8b/templates_run
rm -rf "$TD"; mkdir -p "$TD"; cp $P5/work/8b/templates/4zqk.cif "$TD"/
echo "template dir contents: $(ls $TD)"

nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader -l 2 \
    > $P5/logs/8b/gpu_verify.csv 2>/dev/null &
SMI=$!
trap 'kill $SMI 2>/dev/null || true' EXIT

echo "=== START $(date '+%H:%M:%S') ==="
/usr/bin/time -v $CF/bin/colabfold_batch \
    --msa-mode single_sequence \
    --templates \
    --custom-template-path "$TD" \
    --model-type alphafold2_multimer_v3 \
    --num-models 5 \
    --num-recycle 3 \
    --data ${COLABFOLD_WEIGHTS} \
    --sort-queries-by length \
    --overwrite-existing-results \
    --save-all \
    $P5/work/8a/designs.fasta \
    $P5/runs/8b_verify_template
echo "=== END $(date '+%H:%M:%S') ==="
kill $SMI 2>/dev/null || true
awk -F, '{gsub(/ MiB/,"",$2); if($2+0>m) m=$2+0} END {print "peak_gpu_mem_MiB="m}' $P5/logs/8b/gpu_verify.csv

# ---- direct proof that the binder cannot be templated: query hhsearch ourselves ----
echo "=== hhsearch control: target vs binder against the SAME pdb70 built from the template dir ==="
ls $TD
