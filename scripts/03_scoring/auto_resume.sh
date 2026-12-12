#!/bin/bash
# Wait for the 8B array to leave the queue, then resume any shard that is incomplete.
# Resume is safe: run_rest/resume omit --overwrite-existing-results, so colabfold skips
# every design that already has <jobname>.done.txt.
set -uo pipefail
cd ${PROJECT_ROOT}
JID=$(cat work/8b/8b_jobid.txt)
until [ -z "$(squeue -j $JID -h -o %T 2>/dev/null | tr -d '[:space:]')" ]; do sleep 120; done
echo "=== 8B array $JID left the queue at $(date) ==="
sacct -j $JID --format=JobID%16,State%12,Elapsed,ExitCode | head -12
NEED=()
for k in 0 1 2 3; do
  want=$(ls work/8b/shards/$k/*.a3m 2>/dev/null | wc -l)
  got=$(ls runs/8b/shard$k/*.done.txt 2>/dev/null | wc -l)
  echo "shard $k: $got / $want complete"
  [ "$got" -lt "$want" ] && NEED+=($k)
done
if [ ${#NEED[@]} -eq 0 ]; then
  echo "ALL 4 SHARDS COMPLETE - no resume needed"
else
  LIST=$(IFS=,; echo "${NEED[*]}")
  echo "resuming shards: $LIST"
  R=$(sbatch --parsable --array=$LIST --time=06:00:00 work/8b/resume_8b.sbatch)
  echo "resume array job $R"
  echo $R > work/8b/resume_jobid.txt
fi
