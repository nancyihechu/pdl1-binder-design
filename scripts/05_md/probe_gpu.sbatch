#!/bin/bash
#SBATCH --job-name=mdprobe
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=${PROJECT_ROOT}/logs/md/probe_%x_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/md/probe_%x_%j.err
set -euo pipefail
# SYS and TAG from --export.  A 1 ns probe in its own directory so it cannot touch the
# system's own md.* files (the throughput runs in sys/<SYS> are kept as the A100 record).
P5=${PROJECT_ROOT}
MD=$P5/work/md; S=$MD/sys/$SYS; D=$MD/probe/${SYS}_${TAG}
mkdir -p "$D"; cd "$D"
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
G="mpirun -np 1 gmx_mpi"
hostname; nvidia-smi --query-gpu=name,compute_cap --format=csv,noheader
$G grompp -f $MD/mdp/md.mdp -c $S/npt.gro -t $S/npt.cpt -p $S/topol.top -o md.tpr -maxwarn 2 2>&1 | tail -2
$G mdrun -deffnm md -ntomp ${SLURM_CPUS_PER_TASK:-8} \
     -nb gpu -pme gpu -bonded gpu -update gpu -cpi md.cpt -cpt 5 -maxh 0.4 2>&1 | tail -12
awk '/Performance:/{print "ns/day = "$2"   hours/ns = "$3}' md.log
