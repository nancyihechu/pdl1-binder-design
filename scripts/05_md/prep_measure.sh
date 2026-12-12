#!/bin/bash
# One replicate: PBC repair, then the three measurements.  Every number lands in a
# file a GROMACS tool wrote (.xvg) or in the multi-frame PDB the freesasa step reads.
#
# PBC: `-pbc mol -center` ALONE WAS NOT ENOUGH (see CLAUDE.md, Phase 11C failure 1):
# it re-images each molecule's centre of mass into the box, so once the complex sat
# near a face the binder hopped a whole box vector.  The sequence used is
#   -pbc whole   (repair molecules broken across a face)
#   -pbc nojump  (keep every atom in the image it occupied at t=0, so the two chains
#                 can never end up in different images)
#   -center      (no -pbc flag -> a pure translation, cosmetic, cannot re-image)
#
#   stage 4  convert-tpr            protein-only reference == t=0 (the NPT endpoint)
#   stage 5  trjconv -fit rot+trans FIT ON TargetBB -> target held stationary
#   stage 6  traj -com              binder COM in that target-fitted frame
#   stage 7  rms                    FIT ON BinderBB, RMSD of BinderBB (binder on itself)
#   stage 8  mindist                PBC-AWARE control: target-binder minimum distance
#   stage 9  trjconv -dt $DT -o pdb protein heavy atoms, for the freesasa step
set -euo pipefail
SYS=$1; REP=$2; DT=${3:-50}
P5=${PROJECT_ROOT}
SCR=${SCRATCH}/md/$SYS/r$REP
D=$P5/work/md/prod/$SYS/r$REP
X=$P5/work/md/analysis/xvg/${SYS}_r${REP}
NF=$P5/work/md/analysis/ndx/${SYS}_full.ndx
NP=$P5/work/md/analysis/ndx/${SYS}_prot.ndx
mkdir -p "$SCR"
source /etc/profile.d/modules.sh
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
G="mpirun -np 1 gmx_mpi"
cd "$SCR"
echo "########## $SYS r$REP  $(date +%T) ##########"

echo "0" | $G convert-tpr -s $D/md.tpr -n $NF -o prot.tpr                        >/dev/null 2>&1
echo "0" | $G trjconv -s $D/md.tpr -f $D/md.xtc -n $NF -pbc whole -o w.xtc       >/dev/null 2>&1
echo "0" | $G trjconv -s prot.tpr  -f w.xtc     -n $NP -pbc nojump -o nj.xtc     >/dev/null 2>&1
echo -e "0\n0" | $G trjconv -s prot.tpr -f nj.xtc -n $NP -center -o whole.xtc    >/dev/null 2>&1
echo -e "2\n0" | $G trjconv -s prot.tpr -f whole.xtc -n $NP -fit rot+trans -o fitT.xtc >/dev/null 2>&1
echo "3"       | $G traj -s prot.tpr -f fitT.xtc -n $NP -com -ox ${X}_com_binder.xvg   >/dev/null 2>&1
echo -e "4\n4" | $G rms  -s prot.tpr -f whole.xtc -n $NP -fit rot+trans -o ${X}_rmsd_binder.xvg >/dev/null 2>&1
echo -e "5\n6" | $G mindist -s prot.tpr -f whole.xtc -n $NP -d 0.4 -dt $DT \
                   -od ${X}_mindist.xvg -on ${X}_numcont.xvg                     >/dev/null 2>&1
echo "1"       | $G trjconv -s prot.tpr -f whole.xtc -n $NP -o prot_noh.pdb -dt $DT >/dev/null 2>&1
rm -f w.xtc nj.xtc
echo "--- outputs ---"
stat -c "%n %s" ${X}_com_binder.xvg ${X}_rmsd_binder.xvg ${X}_mindist.xvg prot_noh.pdb
printf "rows com=%s rmsd=%s mindist=%s   pdb MODELs=%s\n" \
  "$(grep -vc '^[@#]' ${X}_com_binder.xvg)" "$(grep -vc '^[@#]' ${X}_rmsd_binder.xvg)" \
  "$(grep -vc '^[@#]' ${X}_mindist.xvg)" "$(grep -c '^MODEL' prot_noh.pdb)"
echo "########## $SYS r$REP done $(date +%T) ##########"
