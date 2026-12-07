#!/bin/bash
# Read-only progress of the latest round-14 run: job state, log tail, scores so far.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round15_run.txt) || { echo "no round-14 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-round15 -o "%.10i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-round15 -S 2026-12-06 -o JobID,State,Elapsed,MaxRSS 2>/dev/null | tail -5
log=$(ls -t "$run"/round15_*.log 2>/dev/null | head -1)
[ -n "$log" ] && { echo "--- log ($log)"; grep "Round 15\|Casts within\| fit \|fitted in\|lag-1\|AR(1)\|FAILED\|failed\|validation \|reserve  \|Red Sea cov90\|DCM, \|done\|rror" "$log" | tail -40
  echo "--- observed DCM numbers per cast"; sed -n '/Observed DCM numbers per cast/,/^.*Raw-file DCM columns/p' "$log"
  echo "--- raw DCM_* columns, day / night, extreme ratios"; sed -n '/Raw-file DCM columns/,/^.*Models:\|^.* fit B /p' "$log" | head -80
  echo "--- DCM of the typical curve, and of individual casts"; grep -A30 "DCM numbers of the TYPICAL CURVE" "$log"; grep -A30 "DCM numbers of INDIVIDUAL CASTS" "$log"
  echo "--- effect of dT and MLD"; grep -A10 "Change in the typical curve" "$log"
  echo "--- held-out DCM scores"; grep -A12 "DCM per cast, simulated" "$log"; grep -A10 "typical curve, predicted" "$log"
  echo "--- coverage by Ocean and depth band"; grep -A3 "cov90 by Ocean and depth band" "$log" | grep -v "^--$"
  echo "--- random-effect SDs"; grep "random-effect SDs" "$log" | tail -8
  echo "--- observed chl / surface at 30-130 m"; grep -A9 "Observed chl / surface chl at 30-130" "$log"
  echo "--- predicted vs observed median, and the 2 km shift"; grep -A9 "predicted vs observed median\|at 2 km minus" "$log"
  echo "--- summary and paired differences"; sed -n '/Summary (held-out casts/,$p' "$log"; }
echo; echo "Plots: $run/results/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round15_plots"
