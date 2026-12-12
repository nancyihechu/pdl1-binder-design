#!/bin/bash
# Collect sweep results into a CSV from the files each run wrote. No hand-typed numbers.
P5=${PROJECT_ROOT}
echo "spec,batch_size,num_replicates,n_designs_written,sampling_elapsed_s,total_wall_s,peak_gpu_mib,max_rss_kb,exit"
for f in "$P5"/logs/bench/bench_*_b*.log; do
    [ -f "$f" ] || continue
    base=$(basename "$f" .log); spec=${base%_b*}; B=${base##*_b}
    gpu="$P5/logs/bench/$base.gpu.csv"
    out="$P5/runs/bench/$base"
    # sampling elapsed: the progress bar's own "H:MM:SS" elapsed field
    el=$(grep -ao '[0-9]:[0-9][0-9]:[0-9][0-9] • ' "$f" | tail -1 | awk '{print $1}')
    s=$(awk -F: '{print $1*3600+$2*60+$3}' <<<"${el:-0:00:00}")
    wall=$(grep -a "Elapsed (wall clock)" "$f" | tail -1 | sed 's/.*: //')
    w=$(awk -F: '{if(NF==3) print $1*3600+$2*60+$3; else print $1*60+$2}' <<<"${wall:-0:0}")
    mem=$(cut -d, -f2 "$gpu" 2>/dev/null | tr -d ' MiB' | sort -n | tail -1)
    rss=$(grep -a "Maximum resident set size" "$f" | tail -1 | sed 's/.*: //')
    rc=$(grep -a "^Exit status:\|Exit status:" "$f" | tail -1 | sed 's/.*: //')
    n=$(ls -d "$out"/inference_samples/*/ 2>/dev/null | wc -l)
    echo "$spec,$B,$((2*B)),$n,$s,$w,$mem,$rss,$rc"
done
