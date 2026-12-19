#!/bin/bash
# Read-only progress of the latest cross-validation run; prints the combined tables once all folds are done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_cv_run.txt) || { echo "no cross-validation run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-cv,dcm-cv-comb -o "%.18i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-cv,dcm-cv-comb -S 2026-12-08 -o JobID%18,State,Elapsed,MaxRSS 2>/dev/null | tail -18
n=$(ls "$run"/results/folds/*_summary.csv 2>/dev/null | wc -l); tot=$(ls "$run"/cv_fold_*.log 2>/dev/null | wc -l)
echo "--- folds finished: $n (logs: $tot)"
for f in $(grep -l "rror\|FAILED\|Killed\|oom" "$run"/cv_fold_*.log 2>/dev/null); do echo "### $f"; tail -15 "$f"; done
c=$(ls -t "$run"/cv_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- combined results"; sed -n '/fits finished/,$p' "$c"
elif [ "$n" -gt 0 ]; then echo "--- combined so far ($n folds, on the login node)"
  source "$run/ibex_environment.sh" >/dev/null 2>&1
  MODE=combine OUT_DIR="$run/results" DATA_DIR=. NTHREADS=1 Rscript --vanilla "$run/cv.R" 2>&1 | sed -n '/fits finished/,$p'
fi
echo; echo "Audit (left-out casts): $run/cv_audit.log   table: $run/results/audit_casts.csv"
