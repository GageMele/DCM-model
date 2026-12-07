#!/bin/bash
# Read-only progress of the latest round-14 run: job state, log tail, scores so far.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round14_run.txt) || { echo "no round-14 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-round14 -o "%.10i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-round14 -S 2026-12-06 -o JobID,State,Elapsed,MaxRSS 2>/dev/null | tail -5
log=$(ls -t "$run"/round14_*.log 2>/dev/null | head -1)
[ -n "$log" ] && { echo "--- log ($log)"; grep "Round 14\|Cast distance from shore\|Casts within\|Matched\| fit \|fitted in\|spread round 3\|lag-1\|AR(1)\|Student-t:\|FAILED\|failed\|validation \|reserve  \|cov90 by\|cov50 by\|P(> 10x)\|done\|rror" "$log" | tail -40
  echo "--- coverage by Ocean and depth band"; grep -A3 "cov90 by Ocean and depth band" "$log" | grep -v "^--$"
  echo "--- random-effect SDs"; grep "random-effect SDs" "$log" | tail -8
  echo "--- observed chl / surface at 30-130 m"; grep -A9 "Observed chl / surface chl at 30-130" "$log"
  echo "--- predicted vs observed median, and the 2 km shift"; grep -A9 "predicted vs observed median\|at 2 km minus" "$log"
  echo "--- summary and paired differences"; sed -n '/Summary (held-out casts/,$p' "$log"; }
echo; echo "Plots: $run/results/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round14_plots"
