#!/bin/bash
# Regenerate the two multi-frame PDBs the movie camera is built from.  They lived in
# session scratch and are NOT durable (CLAUDE.md, Phase 11C), and the scratch is empty
# again, so they are rebuilt here from work/md/prod/ by the same trjconv chain
# prep_measure.sh uses, with -dt 200 -> 251 frames over 0-50 ns.
# The camera in render_movie2.tcl comes from `display resetview` with molecules 0 and 1
# loaded, so both files must exist and be identical to before for the view to match.
set -euo pipefail
SYS=$1; REP=$2
P5=${PROJECT_ROOT}
SCR=${SCRATCH}/md
D=$P5/work/md/prod/$SYS/r$REP
NF=$P5/work/md/analysis/ndx/${SYS}_full.ndx
NP=$P5/work/md/analysis/ndx/${SYS}_prot.ndx
W=$SCR/remake/$SYS; mkdir -p "$W" "$SCR"
source /etc/profile.d/modules.sh
module load gromacs/2022.5_gcc_9.5.0_openmpi_4.1.5_cuda
G="mpirun -np 1 gmx_mpi"
cd "$W"
echo "0" | $G convert-tpr -s $D/md.tpr -n $NF -o prot.tpr                      >/dev/null 2>&1
echo "0" | $G trjconv -s $D/md.tpr -f $D/md.xtc -n $NF -pbc whole -o w.xtc     >/dev/null 2>&1
echo "0" | $G trjconv -s prot.tpr -f w.xtc -n $NP -pbc nojump -o nj.xtc        >/dev/null 2>&1
echo -e "0\n0" | $G trjconv -s prot.tpr -f nj.xtc -n $NP -center -o whole.xtc  >/dev/null 2>&1
echo -e "2\n0" | $G trjconv -s prot.tpr -f whole.xtc -n $NP -fit rot+trans -o fitT.xtc >/dev/null 2>&1
echo "0" | $G trjconv -s prot.tpr -f fitT.xtc -n $NP -o $SCR/movie_${SYS}.pdb -dt 200 >/dev/null 2>&1
rm -f w.xtc nj.xtc
printf "movie_%s.pdb  MODELs=%s  atoms/frame=%s\n" "$SYS" \
  "$(grep -c '^MODEL' $SCR/movie_${SYS}.pdb)" \
  "$(awk '/^MODEL/{n++} n==1 && /^ATOM/{c++} END{print c}' $SCR/movie_${SYS}.pdb)"
