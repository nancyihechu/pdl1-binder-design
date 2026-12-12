#!/bin/bash
#SBATCH --job-name=cms_phase10
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
#SBATCH --array=0-31
#SBATCH --requeue
#SBATCH --output=${PROJECT_ROOT}/logs/physics/cms2_%A_%a.out
#SBATCH --error=${PROJECT_ROOT}/logs/physics/cms2_%A_%a.err
set -euo pipefail
P5=${PROJECT_ROOT}
cd $P5/RFD4-Proteina
export HF_HOME=$PWD/hf_home DATA_PATH=$PWD/data_path OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $P5
echo "node $(hostname)  nproc $(nproc)  alloc ${SLURM_CPUS_PER_TASK:-?}"
mkdir -p work/physics/cms_shards
# ONE process per task, 32 tasks: the first attempt asked for 16 cores but the BATCH STEP
# on this cluster was confined to 1 CPU (nproc printed 1), so Pool(16) oversubscribed one
# core AND 16 surface calculators overran --mem=24G with 322 oom-kill events.
$P5/RFD4-Proteina/.venv/bin/python -I work/physics/cms_worker.py \
    work/physics/cms_shards/cms_${SLURM_ARRAY_TASK_ID}.csv \
    ${SLURM_ARRAY_TASK_ID} 32
