#!/bin/bash
# Read-only progress of the latest basics ladder run: job state, log tail, results so far.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_basics_run.txt) || { echo "no basics run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-basics -o "%.10i %.12j %.9T %.10M %.6C %R" 2>/dev/null
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-basics -S 2026-12-01 -o JobID,State,Elapsed,MaxRSS 2>/dev/null | tail -5
log=$(ls -t "$run"/ladder_*.log 2>/dev/null | head -1)
[ -n "$log" ] && { echo "--- log tail ($log)"; grep -v "^Warning\|estimate.theta\|step failure" "$log" | tail -25; }
res="$run/results/results.csv"
[ -f "$res" ] || { echo "no results yet"; exit 0; }
echo "--- results so far (elpd_cast: higher is better; cov90 target 0.90)"
python3 - "$res" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
by = {}
for r in rows: by.setdefault(r["id"], {})[r["dataset"]] = r
print("%-4s %-30s %6s %10s %6s %6s %6s %10s %6s %6s  %s" % ("id","train","min","val_elpd","rmse","cov90","dcm","res_elpd","rmse","cov90","model"))
for i, d in by.items():
    v, s = d.get("validation", {}), d.get("reserve", {})
    f = lambda x, k, p: (p % float(x[k])) if k in x and x[k] not in ("", "NA") else "-"
    any_ = v or s
    print("%-4s %-30s %6s %10s %6s %6s %6s %10s %6s %6s  %s" % (i, any_["train"][:30], any_["fit_min"], f(v,"elpd_cast","%.0f"), f(v,"rmse","%.3f"),
          f(v,"cov90","%.3f"), f(v,"dcm_mae","%.1f"), f(s,"elpd_cast","%.0f"), f(s,"rmse","%.3f"), f(s,"cov90","%.3f"), any_["what"][:70]))
PY
