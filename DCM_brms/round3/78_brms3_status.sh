#!/bin/bash
# Read-only progress and results of the latest brms round-3 run (BH7) (continuous model).
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_brms3_run.txt 2>/dev/null) || { echo "no brms round-3 run (BH7) recorded"; exit 1; }
echo "run: $run"
echo "--- jobs"
squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.12M %.6C %R" 2>/dev/null | grep -E "JOBID|dcm-bh7"
sacct -u "${USER:-$(whoami)}" -n -X -S 2026-12-06 -o JobID,JobName%20,State,Elapsed,MaxRSS 2>/dev/null | grep dcm-bh7 | tail -6
echo "--- sampling progress (last line per chain) and messages"
for log in $(ls -t "$run"/logs/*.log 2>/dev/null); do
  echo "[$(basename "$log" .log)]"
  for c in 1 2 3 4; do grep "^Chain $c Iteration" "$log" | tail -1; done
  grep -h "brms round 2\|training (every\|depth gaps\|fitted in\|divergen\|scoring \|curves:\|FAILED\|failed\|rror\|treedepth\|Killed\|CANCELLED\|DUE TO TIME\|done$" "$log" | grep -v "^Chain" | tail -12
done
[ -d "$run/results/diag" ] || exit 0
echo; echo "=== results"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
MODE=compare Rscript --vanilla "$run/brms2.R"
echo; echo "Plots: $run/results/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\brms3_plots"
echo "Full posterior of the curves: $run/results/curves/<MODEL>_draws.rds (and the CSV summaries next to it)"
