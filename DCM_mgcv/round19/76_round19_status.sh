#!/bin/bash
# Read-only progress of the latest round-19 run; prints the combined tables once all folds are done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round19_run.txt) || { echo "no round-19 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-r19,dcm-r19-comb -o "%.18i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-r19,dcm-r19-comb -S 2026-12-09 -o JobID%18,State,Elapsed,MaxRSS 2>/dev/null | tail -7
n=$(ls "$run"/results/folds/BH*_summary.csv 2>/dev/null | wc -l); tot=$(ls "$run"/r19_fold_*.log 2>/dev/null | wc -l)
echo "--- folds finished: $n (logs: $tot)"
for f in $(grep -l "rror\|FAILED\|Killed\|oom" "$run"/r19_fold_*.log 2>/dev/null); do echo "### $f"; tail -15 "$f"; done
c=$(ls -t "$run"/r19_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- combined results"; sed -n '/fits finished/,$p' "$c"
elif [ "$n" -gt 0 ]; then echo "--- combined so far ($n folds, on the login node)"
  source "$run/ibex_environment.sh" >/dev/null 2>&1
  MODE=combine OUT_DIR="$run/results" DATA_DIR=. NTHREADS=1 Rscript --vanilla "$run/r19.R" 2>&1 | sed -n '/fits finished/,$p'
fi
echo; echo "Audit: $run/r19_audit.log   per-cast table: $run/results/r19_casts.csv"
