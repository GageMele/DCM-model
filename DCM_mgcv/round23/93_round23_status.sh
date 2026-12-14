#!/bin/bash
# Read-only progress of the latest round-23 run; prints the comparison tables and the plot download line when done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round23_run.txt) || { echo "no round-23 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-r23,dcm-r23-comb,dcm-r23p,dcm-r23p-comb -o "%.18i %.14j %.9T %.10M %.6C %R" 2>/dev/null
echo "--- fold fits finished: $(ls "$run"/results/folds/*_summary.csv 2>/dev/null | wc -l) of 130; plot fits finished: $(grep -l "PLOT DONE" "$run"/r23p_fit_*.log 2>/dev/null | wc -l) of 26"
for f in $(grep -l "rror\|FAILED\|Killed\|oom\|CANCELLED\|TIME LIMIT" "$run"/r23_fold_*.log "$run"/r23p_fit_*.log 2>/dev/null); do echo "### $f"; tail -12 "$f"; done
c=$(ls -t "$run"/r23_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- comparison tables"; sed -n '/fits finished/,$p' "$c"
else echo "--- the comparison tables appear once all 130 fold fits and the summary job have finished"; fi
p=$(ls -t "$run"/r23p_combine_*.log 2>/dev/null | head -1)
if [ -n "$p" ] && grep -q "PLOTCOMBINE DONE" "$p"; then echo "--- plots"; sed -n '/models with curves/,$p' "$p"
  z=$(ls "$run"/round23_plots.* 2>/dev/null | head -1)
  echo; echo "Download the plots: in PowerShell on your PC, from your Downloads folder (Windows scp does not understand ~):"
  echo "  scp meleg@ilogin.ibex.kaust.edu.sa:$z ."
else echo "--- the plots appear once all 26 full-data fits and the plot job have finished"; fi
