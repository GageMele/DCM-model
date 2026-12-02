#!/bin/bash
# Read-only status of the large75, family20, slope75, combo20, tlarge and cast20 campaigns: per-case status, run time,
# diagnostics and scores, job states, and the controller log tail. Changes nothing.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
for name in large75 family20 slope75 combo20 tlarge cast20; do
[ -f logs/latest_${name}_experiment.txt ] || continue
exp=$(cat logs/latest_${name}_experiment.txt)
tok=$(python3 -c "import json;print(json.load(open('$exp/campaign.json'))['token'])")
echo; echo "================ $name  $(basename "$exp")  token $tok  ($(date -u +%FT%TZ))"
echo "--- job states (sacct since 22 Nov)"
sacct -u "$USER" -X -n -P --starttime=2026-11-22 --format=JobName,State | grep "$tok" | cut -d'|' -f2 | sort | uniq -c
echo "--- running / pending fits"
squeue -u "$USER" -h -o "%j %T %M %C" | grep "$tok" | sed "s/dcm-s150-$tok-//" | sort
python3 - "$exp" <<'PY'
import csv, os, sys
exp = sys.argv[1]
with open(os.path.join(exp, "cases.tsv")) as fh: cases = list(csv.DictReader(fh, delimiter="\t"))
def f(r, k, fmt="%.3f"):
    try: return fmt % float(r.get(k, ""))
    except (TypeError, ValueError): return "-"
print("\n--- cases (val = validation casts, conditional on seen date effects; elpd is the joint per-date sum)")
print("\t".join(["case", "label", "status", "h", "rhat", "div", "valRMSE", "resRMSE", "valCov90", "valELPD", "valELPDpop", "onset"]))
for c in cases:
    d = os.path.join(exp, "runs", "case_%03d" % int(c["case_id"]))
    has = lambda n: os.path.exists(os.path.join(d, n))
    s = ("checked" if has("CHECKS_COMPLETE.txt") else "check_failed" if has("CHECKS_FAILED.txt") else
         "fit_failed" if has("FIT_FAILED.txt") else "fit_done" if has("FIT_COMPLETE.txt") else
         "fitting" if os.path.isdir(d) else "not_started")
    r = {}
    for n in ("test_summary.csv", "diagnostic_summary.csv"):
        if has(n):
            with open(os.path.join(d, n)) as fh: r = next(csv.DictReader(fh), {})
            break
    try: h = "%.1f" % (float(r["fit_seconds"]) / 3600)
    except (KeyError, ValueError): h = "-"
    print("\t".join([c["case_id"], c["label"][5:45], s, h, f(r, "max_rhat", "%.4f"), f(r, "divergences", "%.0f"),
        f(r, "validation_conditional_rmse"), f(r, "reserve_conditional_rmse"), f(r, "validation_conditional_coverage90"),
        f(r, "validation_conditional_elpd_date_joint_sum", "%.0f"), f(r, "validation_population_elpd_date_joint_sum", "%.0f"),
        f(r, "validation_conditional_onset50_onset_mae_given_both_detected", "%.1f")]))
    for n in ("FIT_FAILED.txt", "CHECKS_FAILED.txt", "FIGURES_FAILED.txt"):
        if has(n): print("    " + n + ": " + open(os.path.join(d, n)).read().strip().replace("\n", " | ")[:400])
PY
echo "--- controller log tail"
ls -t "$exp"/logs/*controller*.err 2>/dev/null | head -1 | xargs -r tail -n 8
ls -t "$exp"/logs/*controller*.out 2>/dev/null | head -1 | xargs -r tail -n 5
[ -f "$exp/DISPATCHER_RESTART_NEEDED.txt" ] && { echo "!! DISPATCHER_RESTART_NEEDED:"; cat "$exp/DISPATCHER_RESTART_NEEDED.txt"; }
done
echo "=== END"
