#!/bin/bash
# Read-only progress of the latest round-20 plot run; says where the plot zip is once it is done.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round20_plots.txt) || { echo "no round-20 plot run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-r20p,dcm-r20p-comb -o "%.18i %.14j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-r20p,dcm-r20p-comb -S 2026-12-13 -o JobID%18,State,Elapsed,MaxRSS 2>/dev/null | tail -6
for f in "$run"/r20p_fit_*.log; do [ -f "$f" ] || continue; echo "--- $(basename "$f")"; grep -E "fitted|P\(> 1.5x\)|PLOT DONE|rror|Killed" "$f" | tail -5; done
c=$(ls -t "$run"/r20p_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "PLOTCOMBINE DONE" "$c"; then echo "--- plot step"; sed -n '/models with curves/,$p' "$c"
  z=$(ls "$run"/round20_plots.* 2>/dev/null | head -1)
  echo; echo "Download to your PC (run in PowerShell on your computer, not on Ibex):"
  echo "  scp meleg@ilogin.ibex.kaust.edu.sa:$z ~/Downloads/"
else echo "--- the plots appear once all 4 fits and the plot job have finished"; fi
