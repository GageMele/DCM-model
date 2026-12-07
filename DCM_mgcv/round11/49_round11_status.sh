#!/bin/bash
# Read-only progress of the latest round-11 run: job state, log tail, scores so far.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_round11_run.txt) || { echo "no round-11 run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-round11 -o "%.10i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-round11 -S 2026-12-06 -o JobID,State,Elapsed,MaxRSS 2>/dev/null | tail -5
log=$(ls -t "$run"/round11_*.log 2>/dev/null | head -1)
[ -n "$log" ] && { echo "--- log ($log)"; grep "Round 11\|ENSO column\|Density\|casts complete\|Cast distance\|rows with\|Split files\|Unseen-dates\|Observed share\|Matched\| fit \|fitted in\|FAILED\|failed\|validation brier15\|threshold\|done\|rror" "$log" | tail -50
  echo "--- random-effect SDs"; grep "random-effect SDs" "$log" | tail -16
  echo "--- ENSO phase x Region (casts; dates)"; grep -A10 "ENSO phase x Region, primary" "$log" | head -11
  echo "--- predicted minus observed P(> 3x) at 80-140 m"; grep -B12 "P(> 3x) at 80-140" "$log" | grep "fit \|P(> 3x)"
  echo "--- near-reef and ENSO-phase curves (P(>1.5x) minus averaged over casts)"; grep -A9 "P(>1.5x) at\|P(>1.5x) with every cast" "$log"; grep "Note:" "$log"; }
res="$run/results/scores.csv"
[ -f "$res" ] || { echo "no scores yet"; exit 0; }
echo "--- scores so far (brier15/rps lower is better; logscore/elpd higher is better; P(>1.5x) predicted vs observed)"
python3 - "$res" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
f = lambda r, k, p: (p % float(r[k])) if r.get(k) not in (None, "", "NA") else "-"
for ds in ("validation", "reserve", "training"):
    print("-- %s" % ds)
    print("%-5s %8s %7s %8s %14s %14s %7s %11s  %s" % ("id", "brier15", "rps", "logscore", "10-20m pred/obs", "140-150m p/o", "calib15", "cal3/6", "model"))
    for r in rows:
        if r["dataset"] != ds: continue
        print("%-5s %8s %7s %8s %7s/%-6s %7s/%-6s %7s %11s  %s" % (r["id"], f(r,"brier15","%.4f"), f(r,"rps","%.4f"), f(r,"logscore","%.4f"),
              f(r,"pred15_surface","%.3f"), f(r,"obs15_surface","%.3f"), f(r,"pred15_deep","%.3f"), f(r,"obs15_deep","%.3f"),
              f(r,"calib15","%.3f"), f(r,"calib3","%.3f")+"/"+f(r,"calib6","%.3f"), r["what"][:60]))
PY
d="$run/results/deltas.csv"
[ -f "$d" ] && { echo "--- paired differences (model - reference; d*: read validation only; brier15 lower is better, logscore higher is better; |difference| > 2 se is clear)"; column -s, -t < "$d" 2>/dev/null || cat "$d"; }
echo; echo "Plots: $run/results/plots   (copy to your PC in PowerShell:)"
echo "  scp -r meleg@ilogin.ibex.kaust.edu.sa:$run/results/plots \$HOME\\Downloads\\round11_plots"
