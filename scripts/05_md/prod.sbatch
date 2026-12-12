#!/bin/bash
#SBATCH --job-name=mdprod
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=${PROJECT_ROOT}/logs/md/prod_%x_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/md/prod_%x_%j.err
set -euo pipefail
# --export supplies SYS, REP, GENSEED, NSTEPS, GRES_USED, ATTEMPT
# One independent replicate: velocities are REGENERATED from GENSEED (gen-vel=yes,
# continuation=no), so the three replicates of a system are independent trajectories
# from the same equilibrated NPT configuration -- not continuations of one run.
P5=${PROJECT_ROOT}
MD=$P5/work/md; S=$MD/sys/$SYS; D=$MD/prod/$SYS/r$REP
ATTEMPT=${ATTEMPT:-1}; MAXATT=8
mkdir -p "$D"; cd "$D"
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
G="mpirun -np 1 gmx_mpi"
echo "=== $SYS r$REP  attempt $ATTEMPT/$MAXATT  job $SLURM_JOB_ID ==="
hostname; nvidia-smi --query-gpu=name,compute_cap --format=csv,noheader

# mdp written once, from the project's md.mdp, with only the four production overrides.
if [ ! -f prod.mdp ]; then
  sed -e "s/^nsteps .*/nsteps          = $NSTEPS/" \
      -e "s/^continuation .*/continuation    = no/" \
      -e "s/^gen-vel .*/gen-vel         = yes/" \
      $MD/mdp/md.mdp > prod.mdp
  { echo "gen-temp        = 300"; echo "gen-seed        = $GENSEED"; } >> prod.mdp
fi
# tpr built once; a resubmit must reuse it or the seed/step count could drift.
[ -f md.tpr ] || $G grompp -f prod.mdp -c $S/npt.gro -p $S/topol.top -o md.tpr -maxwarn 2 2>&1 | tail -3

# -cpi resumes from md.cpt after a preemption or a wall-clock stop; -maxh leaves 9 min
# of the 4 h limit so GROMACS writes a final checkpoint instead of being killed mid-write.
$G mdrun -deffnm md -ntomp ${SLURM_CPUS_PER_TASK:-8} \
     -nb gpu -pme gpu -bonded gpu -update gpu \
     -cpi md.cpt -cpt 5 -maxh 3.85 2>&1 | tail -20 || true

DONE=0
grep -q "Writing final coordinates" md.log && [ -f md.gro ] && DONE=1
STEP=$(awk '/^ *Step *Time/{getline; print $1}' md.log | tail -1)
echo "=== $SYS r$REP: done=$DONE  last logged step=${STEP:-0} of $NSTEPS ==="
awk '/Performance:/{print "   ns/day = "$2"   hours/ns = "$3}' md.log | tail -1

if [ "$DONE" = "0" ]; then
  if [ "$ATTEMPT" -lt "$MAXATT" ]; then
    # Self-resubmission from INSIDE the Slurm job, not a detached helper shell: the
    # 2026-12-01 auto_resume.sh died with its parent session and never fired.
    cd $MD && sbatch --gres=$GRES_USED --job-name=$SLURM_JOB_NAME \
      --export=ALL,SYS=$SYS,REP=$REP,GENSEED=$GENSEED,NSTEPS=$NSTEPS,GRES_USED=$GRES_USED,ATTEMPT=$((ATTEMPT+1)) \
      prod.sbatch
    echo "=== resubmitted as attempt $((ATTEMPT+1)) ==="
  else
    echo "=== STOPPING: $MAXATT attempts used and the run is still short. Not resubmitting. ==="
  fi
fi
