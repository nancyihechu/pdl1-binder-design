#!/bin/bash
# POST-MAINTENANCE GPU QUEUE  (GPUs return 2026-12-03 08:00; deadline Dec 11)
# Run from PROJECT5. Submits in dependency order. ~18 GPU-h total.
# Nothing here is new science: every command is the one already validated, with the
# inputs already staged and verified. Run the steps you want; they are independent
# except step 3, which needs step 1's children to exist.
set -euo pipefail
P5=${PROJECT_ROOT}
cd $P5/RFD4-Proteina
export HF_HOME=$PWD/hf_home DATA_PATH=$PWD/data_path PATH="$HOME/.local/bin:$PATH"
source .venv/bin/activate
set -a; source scripts/load_local_env.sh; set +a

case "${1:-}" in

job6)  # 1. Job 6 RESUBMIT: f=0.3 on the 186 both-pass fold representatives.
       # The one bond-violating CIF is quarantined and replaced by its fold's runner-up;
       # work/job6/scan_bonds.py reports 186 files / 0 violations. ~4.7 GPU-h.
  ./scripts/launch_generate.sh --njobs 6 --no-foldseek --time 02:00:00 \
      --partition gpu_requeue --gres gpu:A100:1 --overwrite-rundir \
      inputs=$P5/work/job6/stage \
      generation.args.partial_trajectory_fraction_steps=0.3 \
      num_replicates=6 batch_size=16 seed=20261201 \
      recycle_strategy=medium/front_loaded \
      metrics_tags='[ppi_refolding,hotspot_conditioning]' metrics/refolding_oracles=af3 \
      delete_failing_pre_oracle=false compress_outputs=false \
      out_dir=$P5/runs/job6/pd03 run_name_=j6pd03
  ;;

job5)  # 2. Job 5: the AF3 re-score control for set (e)'s 288 representatives, never
       # resubmitted after the Job 4 re-pick. 6 seeds x 288 = 1,728 refolds, ~3.3 GPU-h.
       # After the Job 2 result this is the comparison that makes Job 4's crossover mean
       # something, so it is NOT optional.
  for S in 80001 80002 80003 80004 80005 80006; do
    ./scripts/launch_evaluate.sh --njobs 4 --no-foldseek --time 01:30:00 \
        --partition gpu_requeue --gres gpu:A100:1 \
        inputs=$P5/work/job4/stage \
        metrics_tags='[ppi_refolding,hotspot_conditioning]' \
        metrics/refolding_oracles=af3 \
        +metrics.refolding_oracles.oracle_ppi.seed=$S \
        out_dir=$P5/runs/job5/seed$S run_name_=ctl$S \
        2>&1 | tee $P5/logs/job5/relaunch_$S.log
  done
  ;;

af2-job4)  # 3. AF2 on Job 4's 1,728 children. Needs the pickle route built first:
           #    PATH must carry tools/hhsuite/bin and tools/kalign/bin (see Phase 9 Job 1).
           # ~3.6 GPU-h. Job 4 crossover is NOT reportable until this lands.
  bash $P5/work/postmaint/build_child_af2.sh runs/job4/pd07 job4af2
  TAG=job4af2 sbatch --export=ALL,TAG=job4af2 $P5/work/postmaint/run_child_af2.sbatch
  ;;

*) echo "usage: $0 {job6|job5|af2-job4}"; exit 1;;
esac
