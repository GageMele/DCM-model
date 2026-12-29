#!/bin/bash
# Read-only progress of the brms thinning speed test (90_brms_binbench.sh).
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_brms_binbench_run.txt 2>/dev/null) || { echo "no brms thinning test recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.10M %.6C %R" 2>/dev/null | grep -E "JOBID|dcm-binb"
for f in "$run"/logs/C*_thin*.log; do [ -f "$f" ] || continue; echo "--- $(basename "$f" .log)"
  grep -h "training (every\|TEST ONLY\|rror\|Killed\|CANCELLED\|TIME LIMIT\|BENCH" "$f" | tail -4; grep "^Chain 1 Iteration" "$f" | tail -1; done
c=$(ls -t "$run"/logs/collate_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COLLATE DONE" "$c"; then echo "=== timings"; cat "$c"; else echo "=== the timing table appears once all 8 jobs and the summary job have finished"; fi
