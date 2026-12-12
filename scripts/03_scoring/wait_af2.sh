#!/bin/bash
while squeue -h -j 20054455 2>/dev/null | grep -q .; do sleep 20; done
echo "20054455 left the queue at $(date)"
sacct -j 20054455 --format=JobID%16,State%14,Elapsed,ExitCode 2>/dev/null
echo "done files: $(ls ${PROJECT_ROOT}/runs/job3/af2_reseed/*.done.txt 2>/dev/null|wc -l)/100"
