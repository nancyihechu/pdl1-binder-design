#!/bin/bash
# Wait for 8B shard 3 AND Job 1 to leave the queue, then exit so the session is re-invoked.
cd ${PROJECT_ROOT}
while squeue -h -j 20036575,20041091 -o "%i" 2>/dev/null | grep -q .; do sleep 60; done
echo "8B shard3 + Job1 both out of the queue at $(date)"
echo "8B: $(ls runs/8b/shard*/*.done.txt 2>/dev/null|wc -l)/1524"
echo "Job1: $(ls runs/job1/shard*/*.done.txt 2>/dev/null|wc -l)/1382"
