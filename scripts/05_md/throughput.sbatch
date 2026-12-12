#!/bin/bash
#SBATCH --job-name=mdthru
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=01:30:00
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=${PROJECT_ROOT}/logs/md/thru_%x_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/md/thru_%x_%j.err
set -euo pipefail
P5=${PROJECT_ROOT}
MD=$P5/work/md; D=$MD/sys/$SYS; cd "$D"
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
G="mpirun -np 1 gmx_mpi"
hostname; nvidia-smi --query-gpu=name --format=csv,noheader
# 1 ns production from the NPT endpoint.  -cpi makes a requeue resume instead of restart,
# so preemption on gpu_requeue costs nothing (and -maxh keeps the checkpoint fresh).
$G grompp -f $MD/mdp/md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 2 2>&1 | tail -2
$G mdrun -deffnm md -ntomp ${SLURM_CPUS_PER_TASK:-8} \
     -nb gpu -pme gpu -bonded gpu -update gpu \
     -cpi md.cpt -cpt 5 -maxh 1.2 2>&1 | tail -25
echo "=== PERFORMANCE $SYS ==="
grep -A3 -E "^ *Core t|Performance:" md.log | tail -8
awk '/Performance:/{print "ns/day = "$2"   hours/ns = "$3}' md.log
