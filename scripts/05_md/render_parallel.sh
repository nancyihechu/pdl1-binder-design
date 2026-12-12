#!/bin/bash
# Render a frame range in N parallel VMD processes.
# `render TachyonInternal` is the CPU ray tracer and runs on ONE core (measured: 88-93 %
# CPU, GPU 0 % even though this node's L40S offers TachyonL/OptiX, and 12 frames/min).
# The GPU renderer is a different renderer and would not match the frames already on
# disk, so the frames are split across cores instead.
# usage: render_parallel.sh <ribbon|surface> <mols> <first> <last> <nworkers>
set -euo pipefail
P5=${PROJECT_ROOT}
L=${SCRATCH}/md
MODE=$1 ; MOLS=$2 ; FIRST=$3 ; LAST=$4 ; N=$5
TOT=$((LAST-FIRST+1)) ; CH=$(( (TOT + N - 1) / N ))
pids=()
for ((i=0;i<N;i++)); do
  a=$((FIRST + i*CH)) ; b=$((a + CH - 1)) ; [ $b -gt $LAST ] && b=$LAST
  [ $a -gt $LAST ] && continue
  bash "$P5/work/md/analysis/scripts/render.sh" "$MODE" "$MOLS" "$a" "$b" \
       > "$L/rp_${MODE}_${i}.log" 2>&1 &
  pids+=($!)
done
ok=0
for p in "${pids[@]}"; do if wait "$p"; then ok=$((ok+1)); fi; done
dn=$(cat "$L"/rp_${MODE}_*.log | grep -ac RENDER_DONE || true)
echo "$MODE: ${#pids[@]} workers, $ok exited 0, $dn reported RENDER_DONE"
