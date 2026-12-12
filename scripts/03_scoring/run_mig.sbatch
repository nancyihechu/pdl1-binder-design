#!/bin/bash
#SBATCH --job-name=migprobe
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:1g.10gb:1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=${PROJECT_ROOT}/logs/probe/mig_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/probe/mig_%j.err
P5=${PROJECT_ROOT}
CF=${COLABFOLD_ENV}
echo "=== NODE ==="; hostname
nvidia-smi --query-gpu=name,compute_cap,driver_version,memory.total --format=csv,noheader
echo "=== TEST 1: AF3 oracle image (the thing that died on the V100) ==="
set -a; source $P5/RFD4-Proteina/scripts/load_local_env.sh >/dev/null 2>&1; set +a
apptainer run --nv "$AF3_IMAGE" python -c "
import jax, jax.numpy as jnp
print('jax',jax.__version__,jax.devices())
print('matmul',float((jnp.ones((512,512))@jnp.ones((512,512)))[0,0]))
" && echo "AF3_IMAGE: PASS" || echo "AF3_IMAGE: FAIL"
echo "=== TEST 2: colabfold 1 design via the pickle route ==="
mkdir -p $P5/runs/probe/mig_af2; cp $P5/work/probe/*.pickle $P5/runs/probe/mig_af2/
timeout 1200 $CF/bin/colabfold_batch --model-type alphafold2_multimer_v3 --num-models 1 \
  --num-recycle 3 --data ${COLABFOLD_WEIGHTS} \
  --host-url http://127.0.0.1:1 --overwrite-existing-results \
  $P5/work/probe/a3m $P5/runs/probe/mig_af2 > $P5/logs/probe/mig_cf.log 2>&1 \
  && echo "COLABFOLD: PASS ($(ls $P5/runs/probe/mig_af2/*rank_001*.pdb 2>/dev/null|wc -l) pdb)" \
  || { echo "COLABFOLD: FAIL"; tail -5 $P5/logs/probe/mig_cf.log; }
