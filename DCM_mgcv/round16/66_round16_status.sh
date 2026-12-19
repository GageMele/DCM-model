#!/bin/bash
# Read-only progress of the latest round-16 run: job state, fits, held-out scores and DCM tables.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round16_run.txt) || { echo "no round-16 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-round16 -o "%.10i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-round16 -S 2026-12-08 -o JobID,State,Elapsed,MaxRSS 2>/dev/null | tail -3
log=$(ls -t "$run"/round16_*.log 2>/dev/null | head -1)
[ -z "$log" ] && { echo "no log yet"; exit 0; }
# print each block: the header line plus n lines after it
blk(){ awk -v pat="$1" -v n="$2" 'index($0,pat){c=n+1} c>0{print;c--}' "$log"; }
echo "--- progress"; grep " fit \|fitted in\|AR(1) fitted\|FAILED\|failed\|rror\|done" "$log" | tail -20
echo "--- held-out per model"; grep "validation  elpd\|reserve     elpd\|Red Sea cov90\|DCM, [0-9]* casts\| fit [A-Z]" "$log" | grep -v "terms:"
echo "--- per-cast DCM, simulated vs held-out (each model: validation, then reserve)"; blk "DCM per cast, simulated new casts" 9
echo "--- per-cast DCM of all primary casts, simulated vs observed"; blk "DCM numbers of INDIVIDUAL CASTS" 33 | grep "Region\|INDIVIDUAL\|new casts, 2 km\|observed casts"
echo "--- typical curve (2 km)"; blk "DCM numbers of the TYPICAL CURVE" 26 | grep "TYPICAL\|setting\|2 km"
echo "--- predicted vs observed median chl / surface by depth band"; blk "predicted vs observed median chl" 9
echo "--- summary and paired differences"; sed -n '/Summary (held-out casts/,$p' "$log"
echo; echo "Plots: $run/results/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round16_plots"
