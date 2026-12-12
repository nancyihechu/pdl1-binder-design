#!/bin/bash
#SBATCH --job-name=hwprobe
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:1
#SBATCH --exclude=g001,g002,g003,g004,g005,g006,g007,g008,g009,g010,g011,g012,g013,g014,g015,g016,g017,g021,g022,g023,g024,g025,g026,g027,g028
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=${PROJECT_ROOT}/logs/probe/probe_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/probe/probe_%j.err
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
echo "=== NODE ==="; hostname
nvidia-smi --query-gpu=name,compute_cap,driver_version --format=csv,noheader
echo "=== TEST 1: the AF3 oracle image (this is what failed on the V100) ==="
set -a; source $P5/RFD4-Proteina/scripts/load_local_env.sh >/dev/null 2>&1; set +a
apptainer run --nv "$AF3_IMAGE" python -c "
import jax, jax.numpy as jnp
print('jax', jax.__version__, jax.devices())
print('matmul ok', float((jnp.ones((512,512))@jnp.ones((512,512)))[0,0]))
" && echo "AF3_IMAGE: PASS" || echo "AF3_IMAGE: FAIL"
echo "=== TEST 2: colabfold, 1 design, pickle route ==="
mkdir -p $P5/runs/probe/af2
cp $P5/work/probe/*.pickle $P5/runs/probe/af2/
timeout 900 $CF/bin/colabfold_batch --model-type alphafold2_multimer_v3 --num-models 1 \
    --num-recycle 3 --data ${COLABFOLD_WEIGHTS} \
    --host-url http://127.0.0.1:1 --overwrite-existing-results \
    $P5/work/probe/a3m $P5/runs/probe/af2 >/dev/null 2>&1 \
  && echo "COLABFOLD: PASS ($(ls $P5/runs/probe/af2/*rank_001*.pdb 2>/dev/null|wc -l) pdb)" \
  || echo "COLABFOLD: FAIL"
