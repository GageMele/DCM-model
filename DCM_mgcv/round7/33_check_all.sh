#!/bin/bash
# Read-only check after the Ibex outage (4 Dec 2026): round 6, the brms tlarge and cast20 runs,
# jobs ended by the outage, and why S5H_2023 job 56910768 can never start. Changes nothing.
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
U="${USER:-$(whoami)}"
echo "################ 1. mgcv round 6"
if [ -f logs/latest_round6_run.txt ]; then
  if [ -f 32_round6_status.sh ]; then bash 32_round6_status.sh; else
    run=$(cat logs/latest_round6_run.txt); echo "run: $run"; ls -la "$run/results" 2>/dev/null; cat "$run/results/scores.csv" 2>/dev/null; cat "$run/results/deltas.csv" 2>/dev/null; fi
else echo "round 6 was never submitted (no logs/latest_round6_run.txt)"; fi

echo; echo "################ 2. brms tlarge and cast20"
sacct -u "$U" -X -n -j 56748222,56748334,56912686,56912776,56912777,56912778 -o JobID,JobName%28,State%14,ExitCode,Start,End,Elapsed 2>/dev/null
for name in tlarge cast20; do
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

echo; echo "################ 3. jobs that ended badly since 2 Dec (outage: NODE_FAIL / FAILED / CANCELLED / TIMEOUT)"
sacct -u "$U" -X -n -S 2026-12-02 -s NF,F,CA,TO,OOM,PR -o JobID,JobName%28,State%14,ExitCode,End,Elapsed 2>/dev/null | head -60

echo; echo "################ 4. S5H_2023 job 56910768 (DependencyNeverSatisfied)"
j=56910768
scontrol show job $j 2>/dev/null | tr ' ' '\n' | grep -E '^(JobName|JobState|Reason|Dependency|SubmitTime|WorkDir|Command|StdOut)='
parents=$(scontrol show job $j 2>/dev/null | grep -o 'Dependency=[^ ]*' | grep -oE '[0-9]{6,}' | sort -u)
echo "--- the job(s) it waits on"
for p in $parents; do sacct -j "$p" -X -n -o JobID,JobName%28,State%14,ExitCode,Start,End,Elapsed 2>/dev/null; done
for p in $parents; do sacct -j "$p" -n -o JobID%20,State%14,ExitCode,MaxRSS,Elapsed 2>/dev/null | head -6; done
echo "--- pending jobs that wait on $j (they can never start either)"
squeue -u "$U" -h -t PD -o "%i %j %r %E" | grep "$j" || echo "(none)"
echo "--- every pending job whose dependency can never be met"
squeue -u "$U" -h -t PD -o "%i %j %r %E" | grep -i never || echo "(none)"
echo "--- S5H jobs since 25 Nov, by name and state"
sacct -u "$U" -X -n -P -S 2026-11-25 -o JobName,State 2>/dev/null | grep '^S5H' | sort | uniq -c | head -30
echo "=== END (paste all of this back to Claude)"
