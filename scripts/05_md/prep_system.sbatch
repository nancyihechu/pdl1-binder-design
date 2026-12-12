#!/bin/bash
#SBATCH --job-name=mdprep
#SBATCH --account=${SLURM_ACCOUNT}
#SBATCH --partition=gpu_requeue
#SBATCH --gres=gpu:A100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=${PROJECT_ROOT}/logs/md/prep_%x_%j.out
#SBATCH --error=${PROJECT_ROOT}/logs/md/prep_%x_%j.err
set -euo pipefail
# SYS and INPDB come from --export
P5=${PROJECT_ROOT}
MD=$P5/work/md
D=$MD/sys/$SYS
mkdir -p "$D"; cd "$D"
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
G="mpirun -np 1 gmx_mpi"          # every gmx tool calls MPI_Init; srun-direct-launch fails
hostname; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader; nproc
echo "=== SYSTEM $SYS  from $INPDB ==="

# 1. topology.  -ignh: strip any input hydrogens and let the force field place them.
#    disulfides are auto-detected by SG-SG distance; HIS protonation is pdb2gmx's
#    automatic hydrogen-bond-based choice (recorded here rather than chosen by hand).
$G pdb2gmx -f "$INPDB" -o proc.gro -p topol.top -i posre.itp \
           -ff amber99sb-ildn -water tip3p -ignh 2>&1 | tee pdb2gmx.log | tail -5

# 2. dodecahedral box, 1.2 nm clearance
$G editconf -f proc.gro -o box.gro -c -d 1.2 -bt dodecahedron 2>&1 | tee editconf.log | tail -4

# 3. solvate
$G solvate -cp box.gro -cs spc216.gro -o solv.gro -p topol.top 2>&1 | tee solvate.log | tail -4

# 4. neutralise + 0.15 M NaCl
$G grompp -f $MD/mdp/em.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 2 2>&1 | tail -3
echo SOL | $G genion -s ions.tpr -o solv_ions.gro -p topol.top \
     -pname NA -nname CL -neutral -conc 0.15 2>&1 | tee genion.log | tail -6

# 5. minimise
$G grompp -f $MD/mdp/em.mdp -c solv_ions.gro -p topol.top -o em.tpr -maxwarn 2 2>&1 | tail -2
# NO -cpi/-noappend here: -noappend renames the output to em.part0001.gro and the next
# grompp -c em.gro then has no input (this failed job 20087671).  EM takes ~1 min, so
# there is nothing worth checkpointing; -cpi is used from NVT onwards, where it matters.
$G mdrun -deffnm em -ntomp ${SLURM_CPUS_PER_TASK:-8} -nb gpu 2>&1 | tail -6

# 6. NVT, restrained
$G grompp -f $MD/mdp/nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 2 2>&1 | tail -2
$G mdrun -deffnm nvt -ntomp ${SLURM_CPUS_PER_TASK:-8} \
     -nb gpu -pme gpu -bonded gpu -update gpu -cpi nvt.cpt 2>&1 | tail -8

# 7. NPT, restrained
$G grompp -f $MD/mdp/npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 2 2>&1 | tail -2
$G mdrun -deffnm npt -ntomp ${SLURM_CPUS_PER_TASK:-8} \
     -nb gpu -pme gpu -bonded gpu -update gpu -cpi npt.cpt 2>&1 | tail -8

# 8. record the numbers
{
  # `grep ... | head -N` takes SIGPIPE when head closes the pipe, and under the script's
  # `set -o pipefail` that aborts the whole job AFTER all the mdruns have succeeded
  # (job 20087896 died exit 13 here with npt.gro already on disk).  Disable pipefail for
  # the reporting block only; nothing in it can fail in a way that matters.
  set +o pipefail
  echo "system: $SYS"
  echo "input:  $INPDB"
  grep -E "^ *System|Protein|SOL|NA |CL " topol.top | tail -8
  echo "--- box (editconf) ---";  grep -E "new box volume|box vectors|diameter" editconf.log | head -5
  echo "--- solvate ---";         grep -E "Number of solvent molecules|Volume" solvate.log | head -3
  echo "--- genion ---";          grep -E "Will try|Replacing|number of (positive|negative)" genion.log | head -5
  echo "--- atoms ---";           head -2 solv_ions.gro | tail -1
  echo "--- box vectors (gro last line) ---"; tail -1 npt.gro
} > prep_summary.txt
cat prep_summary.txt
echo "=== PREP DONE $SYS ==="
