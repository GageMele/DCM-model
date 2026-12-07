#!/bin/bash
# Read-only progress and results of the latest final brms fit (47_brms_final.sh): job state, sampling
# progress, diagnostics, posterior predictive check, calibration, near-reef table, priorsense.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_brms_final_run.txt 2>/dev/null) || { echo "no final run recorded"; exit 1; }
echo "run: $run"
echo "--- jobs"
squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.12M %.6C %R" 2>/dev/null | grep -E "JOBID|dcm-final"
sacct -u "${USER:-$(whoami)}" -n -X -S 2026-12-06 -o JobID,JobName%20,State,Elapsed,MaxRSS 2>/dev/null | grep dcm-final | tail -5
echo "--- sampling progress (last line per chain) and messages"
for log in $(ls -t "$run"/logs/*.log 2>/dev/null); do
  echo "[$(basename "$log" .log)]"
  for c in 1 2 3 4; do grep "^Chain $c Iteration" "$log" | tail -1; done
  grep -h "brms round 1\|training (every\|fitted in\|reconstruction\|near-reef\|priorsense\|FAILED\|failed\|rror\|Killed\|CANCELLED\|DUE TO TIME\|done$" "$log" | grep -v "^Chain" | tail -10
done
[ -d "$run/results/diag" ] || exit 0
echo; echo "=== results"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
MODE=compare Rscript --vanilla "$run/brms1g.R"
echo; echo "Plots: $run/results/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\brms_final_plots"
