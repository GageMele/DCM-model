#!/bin/bash
# Read-only progress of the latest round-22 run (depth binning test); prints the tables and the plot download line when done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round22_run.txt) || { echo "no round-22 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-r22,dcm-r22-comb -o "%.18i %.14j %.9T %.10M %.6C %R" 2>/dev/null
echo "--- fits finished: $(ls "$run"/results/folds/*_summary.csv 2>/dev/null | wc -l) of 39"
for f in $(grep -l "rror\|FAILED\|Killed\|oom\|CANCELLED\|TIME LIMIT" "$run"/r22_fit_*.log 2>/dev/null); do echo "### $f"; tail -12 "$f"; done
grep -h "fitted .* in .* min" "$run"/r22_fit_*.log 2>/dev/null | sed 's/^/    /'
c=$(ls -t "$run"/r22_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- results"; sed -n '/fits finished/,$p' "$c"
  z=$(ls "$run"/round22_plots.* 2>/dev/null | head -1)
  echo; echo "Download the plots: in PowerShell on your PC, from your Downloads folder (Windows scp does not understand ~):"
  echo "  scp meleg@ilogin.ibex.kaust.edu.sa:$z ."
else echo "--- the results appear once all 39 fits and the summary job have finished"; fi
