#!/bin/bash
# Read-only wrap-up of the shape150 campaign. Submits, cancels and deletes nothing.
#  1) Why every unfinished case stopped (markers + Slurm accounting for each fit/check job).
#  2) The state of the controller chain (last controllers, log tail, restart flags).
#  3) Refreshes the result tables from existing outputs (04_collect_results.R; no refits).
#  4) Packs a small archive (tables only, no fits or draws) to download.
set -uo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
exp=$(cat logs/latest_shape150_experiment.txt)
tok=$(python3 -c "import json;print(json.load(open('$exp/campaign.json'))['token'])" 2>/dev/null || echo 77caaba437)
stamp=$(date -u +%Y%m%dT%H%M%SZ)
out="$root/logs/shape150_wrapup_$stamp"
mkdir -p "$out"
echo "experiment: $exp"
echo "token: $tok    now: $stamp"
[ -f "$exp/CAMPAIGN_FINISHED.txt" ] && { echo "CAMPAIGN_FINISHED:"; cat "$exp/CAMPAIGN_FINISHED.txt"; }
[ -f "$exp/DISPATCHER_RESTART_NEEDED.txt" ] && { echo "!! DISPATCHER_RESTART_NEEDED:"; cat "$exp/DISPATCHER_RESTART_NEEDED.txt"; }
ls "$exp"/scheduler/*.rejected.json 2>/dev/null | wc -l | xargs echo "deferral markers (*.rejected.json):"

# Slurm accounting for every job of this campaign, and what is still in the queue.
sacct -u "$USER" -X -n -P --starttime=2026-10-22 --format=JobID,JobName%60,State,Elapsed,Start,End \
  | grep -- "-$tok-" > "$out/sacct_shape150.txt"
squeue -u "$USER" -h -o "%j|%T" | grep -- "-$tok-" > "$out/squeue_shape150.txt"
echo "shape150 jobs in accounting: $(wc -l < "$out/sacct_shape150.txt");  still queued/running: $(wc -l < "$out/squeue_shape150.txt")"

echo; echo "=== controllers (last 4)"
grep -- "-controller_" "$out/sacct_shape150.txt" | sort -t'|' -k1,1n | tail -4 | awk -F'|' '{printf "%s %s %s elapsed %s end %s\n",$2,$1,$3,$4,$6}' | sed "s/dcm-s150-$tok-//"
c_err=$(ls -t "$exp"/logs/*controller*.err 2>/dev/null | head -1)
c_out=$(ls -t "$exp"/logs/*controller*.out 2>/dev/null | head -1)
[ -n "$c_err" ] && { echo "--- tail $(basename "$c_err")"; tail -n 15 "$c_err"; }
[ -n "$c_out" ] && { echo "--- tail $(basename "$c_out")"; tail -n 8 "$c_out"; }

echo; echo "=== per-case status"
python3 - "$exp" "$out" "$tok" <<'PY'
import collections, csv, os, re, sys
exp, out, tok = sys.argv[1:4]
jobs = collections.defaultdict(list)
for line in open(os.path.join(out, "sacct_shape150.txt")):
    p = line.rstrip("\n").split("|")
    if len(p) < 6: continue
    m = re.search(r"-(fit|check)_(\d{3})$", p[1].strip())
    if m: jobs[(m.group(1), int(m.group(2)))].append((p[0], p[2].split()[0] if p[2].strip() else "", p[3], p[5]))
for v in jobs.values(): v.sort(key=lambda j: int(re.match(r"\d+", j[0]).group()))
queued = {l.split("|")[0].rsplit("-", 1)[-1] for l in open(os.path.join(out, "squeue_shape150.txt")) if "|" in l}
cases = list(csv.DictReader(open(os.path.join(exp, "cases.tsv")), delimiter="\t"))
rows = []
for c in cases:
    i = int(c["case_id"]); d = os.path.join(exp, "runs", "case_%03d" % i)
    has = lambda n: os.path.exists(os.path.join(d, n))
    deferred = os.path.exists(os.path.join(exp, "scheduler", "fit_%03d.rejected.json" % i))
    s = ("checked" if has("CHECKS_COMPLETE.txt") else "check_failed" if has("CHECKS_FAILED.txt") else
         "fit_failed" if has("FIT_FAILED.txt") else "fit_done_unchecked" if has("FIT_COMPLETE.txt") else
         ("in_queue" if "fit_%03d" % i in queued else "stopped_no_marker") if os.path.isdir(d) else
         "deferred" if deferred else "never_submitted")
    fj = jobs.get(("fit", i), []); cj = jobs.get(("check", i), [])
    lf = fj[-1] if fj else ("", "", "", "")
    reason = ""
    if has("FIT_FAILED.txt"): reason = open(os.path.join(d, "FIT_FAILED.txt")).read().strip().replace("\n", " | ")[:150]
    rows.append(dict(case_id=i, label=c["label"], equation=c["equation"], fraction=c["fraction"], split=c["split"],
        mode=c["mode"], k_depth=c["k_depth"], k_profile=c["k_profile"], status=s, fit_jobs=len(fj),
        last_fit_job=lf[0], last_fit_state=lf[1], last_fit_elapsed=lf[2], last_fit_end=lf[3],
        check_jobs=len(cj), last_check_state=cj[-1][1] if cj else "", fit_failed_text=reason))
with open(os.path.join(out, "shape150_case_status.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
order = ["checked", "fit_done_unchecked", "fit_failed", "stopped_no_marker", "in_queue", "check_failed", "deferred", "never_submitted"]
tab = collections.Counter((r["mode"] if r["mode"] == "prior" else r["fraction"], r["status"]) for r in rows)
groups = sorted({g for g, _ in tab}, key=lambda g: (g == "prior", float(g) if g != "prior" else 9))
print("fraction\t" + "\t".join(o[:14] for o in order))
for g in groups: print(g + "\t\t" + "\t".join(str(tab[(g, o)]) for o in order))
print("total\t\t" + "\t".join(str(sum(tab[(g, o)] for g in groups)) for o in order))
print("\nlast Slurm state of the fit job, by status:")
for s in order[1:]:
    cnt = collections.Counter(r["last_fit_state"] or "none" for r in rows if r["status"] == s)
    if cnt: print("  %-20s %s" % (s, dict(cnt)))
fail_text = collections.Counter(r["fit_failed_text"][:90] for r in rows if r["status"] == "fit_failed")
print("\nFIT_FAILED.txt texts:")
for t, n in fail_text.most_common(): print("  %3d  %s" % (n, t))
print("\nevery case that is not checked:")
print("case\tfrac\tsplit\tequation\tk\tstatus\tfit_jobs\tlast_state\telapsed\tend")
for r in rows:
    if r["status"] != "checked":
        print("\t".join(map(str, [r["case_id"], r["fraction"], r["split"][:12], r["equation"][:22], r["k_depth"] + ("/" + r["k_profile"] if r["k_profile"] != "uniform" else ""),
            r["status"], r["fit_jobs"], r["last_fit_state"], r["last_fit_elapsed"], r["last_fit_end"][:16]])))
PY

echo; echo "=== refreshing result tables from existing outputs (no refits)"
( source "$exp/ibex_environment.sh" && Rscript --vanilla "$exp/04_collect_results.R" "$exp" ) > "$out/collector.log" 2>&1
echo "collector exit code: $?   (log: $out/collector.log)"; tail -n 5 "$out/collector.log"

for f in shape_results.csv all_results.csv planned_paired_contrasts.csv all_shape_by_region.csv all_shape_onset_scores.csv; do
  [ -f "$exp/results/$f" ] && cp "$exp/results/$f" "$out/"
done
cp "$exp/cases.tsv" "$out/"
tar -czf "$out.tar.gz" -C "$root/logs" "$(basename "$out")"
echo; echo "=== archive"
ls -lh "$out.tar.gz"
echo "Download from Windows PowerShell:"
echo "  scp meleg@ilogin.ibex.kaust.edu.sa:$out.tar.gz \$HOME\\Downloads\\"
echo "=== END"
