#!/bin/bash
# Read-only progress of the latest round-17 run; prints the combined tables once all folds are done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round17_run.txt) || { echo "no round-17 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-r17,dcm-r17-comb -o "%.18i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-r17,dcm-r17-comb -S 2026-12-09 -o JobID%18,State,Elapsed,MaxRSS 2>/dev/null | tail -23
n=$(ls "$run"/results/folds/*_summary.csv 2>/dev/null | wc -l); tot=$(ls "$run"/r17_fold_*.log 2>/dev/null | wc -l)
echo "--- folds finished: $n (logs: $tot)"
for f in $(grep -l "rror\|FAILED\|Killed\|oom" "$run"/r17_fold_*.log 2>/dev/null); do echo "### $f"; tail -15 "$f"; done
c=$(ls -t "$run"/r17_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- combined results"; sed -n '/fits finished/,$p' "$c"
elif [ "$n" -gt 0 ]; then echo "--- combined so far ($n folds, on the login node)"
  source "$run/ibex_environment.sh" >/dev/null 2>&1
  MODE=combine OUT_DIR="$run/results" DATA_DIR=. NTHREADS=1 Rscript --vanilla "$run/r17.R" 2>&1 | sed -n '/fits finished/,$p'
fi
echo; echo "Audit: $run/r17_audit.log   per-cast table: $run/results/r17_casts.csv"
