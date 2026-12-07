#!/bin/bash
# Read-only progress of the latest brms round-1 run: job states, sampling progress per model,
# diagnostics and scores of the finished models, and the comparison (vs B1w and vs mgcv Q1).
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_brms1_run.txt 2>/dev/null) || { echo "no brms round-1 run recorded"; exit 1; }
echo "run: $run"
echo "--- jobs"
squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.12M %.6C %R" 2>/dev/null | grep -E "JOBID|dcm-brms1"
sacct -u "${USER:-$(whoami)}" -n -X -S 2026-12-04 -o JobID,JobName%20,State,Elapsed,MaxRSS 2>/dev/null | grep dcm-brms1 | tail -14
echo "--- sampling progress (last line per chain) and messages"
for log in $(ls -t "$run"/logs/*.log 2>/dev/null); do
  m=$(basename "$log" .log)
  echo "[$m]"
  for c in 1 2 3 4; do grep "^Chain $c Iteration" "$log" | tail -1; done
  grep -h "brms round 1\|training (every\|fitted in\|divergen\|reconstruction\|scoring \|SCORING FAILED\|scoring failed\|Error\|error\|rror:\|treedepth\|done$\|Killed\|CANCELLED\|DUE TO TIME" "$log" | grep -v "^Chain" | tail -12
done
res="$run/results"
ls "$res"/diag/*_scores.csv >/dev/null 2>&1 || { echo; echo "no model scored yet"; exit 0; }
echo; echo "=== comparison of the finished models"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
cmp="$run/brms1.R"; [ -f "$run/brms1_compare.R" ] && cmp="$run/brms1_compare.R"
MODE=compare Rscript --vanilla "$cmp"
echo; echo "Plots: $res/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$res/plots \$HOME\\Downloads\\brms1_plots"
