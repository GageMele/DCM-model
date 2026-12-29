#!/bin/bash
# Read-only progress of the latest round-20 run; prints the combined tables once all folds are done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round20_run.txt) || { echo "no round-20 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-r20,dcm-r20-comb -o "%.18i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-r20,dcm-r20-comb -S 2026-12-09 -o JobID%18,State,Elapsed,MaxRSS 2>/dev/null | tail -22
n=$(ls "$run"/results/folds/*_summary.csv 2>/dev/null | wc -l); tot=$(ls "$run"/r20_fold_*.log 2>/dev/null | wc -l)
echo "--- folds finished: $n (logs: $tot)"
for f in $(grep -l "rror\|FAILED\|Killed\|oom" "$run"/r20_fold_*.log 2>/dev/null); do echo "### $f"; tail -15 "$f"; done
c=$(ls -t "$run"/r20_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- combined results"; sed -n '/fits finished/,$p' "$c"
else echo "--- the combined tables appear here once all 20 fits and the combine job have finished"
fi
echo; echo "Audit: $run/r20_audit.log   per-cast table: $run/results/r20_casts.csv"
