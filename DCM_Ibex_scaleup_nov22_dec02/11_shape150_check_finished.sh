#!/bin/bash
# Close shape150 and score its 7 finished-but-unchecked 75% fits (cases 73 79 80 82 83 85 138).
#  1) Defers the 13 never-submitted fits (75%/100% regional k and tensors; they cannot finish
#     in the 7-day limit) with reversible scheduler/fit_NNN.rejected.json markers.
#  2) Runs ONE scheduler pass from the login node (no long-running controller). That pass
#     marks the 25 timed-out runs as FIT_FAILED (the frozen scheduler's normal rule), submits
#     7 check jobs (4 CPU / 64 GB each), and refreshes the result tables.
# No model fit is submitted, cancelled or deleted.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
exp=$(cat logs/latest_shape150_experiment.txt)
echo "experiment: $exp"
source "$exp/ibex_environment.sh"

python3 - "$exp" <<'PY'
import sys, datetime
from pathlib import Path
exp = Path(sys.argv[1]); sys.path.insert(0, str(exp))
import scheduler as s
ledger = s.Ledger(exp); records = ledger.records(); live = s.live_jobs()
running = [(k, r["job_id"]) for k, r in records.items() if k.startswith("controller_") and r["job_id"] in live]
if running: sys.exit("A shape150 controller is already queued/running: %s. Nothing changed." % running)
unsubmitted = [int(c["case_id"]) for c in s.read_cases(exp)
               if "fit_%03d" % int(c["case_id"]) not in records and not (exp / "runs" / ("case_%03d" % int(c["case_id"]))).exists()]
expected = [140, 141] + list(range(178, 189))
if sorted(unsubmitted) != expected:
    sys.exit("Expected never-submitted fits %s, found %s. Nothing changed; paste this to Claude." % (expected, sorted(unsubmitted)))
unchecked = [int(c["case_id"]) for c in s.read_cases(exp)
             if (exp / "runs" / ("case_%03d" % int(c["case_id"])) / "FIT_COMPLETE.txt").exists()
             and not any((exp / "runs" / ("case_%03d" % int(c["case_id"])) / m).exists() for m in ("CHECKS_COMPLETE.txt", "CHECKS_FAILED.txt"))
             and "check_%03d" % int(c["case_id"]) not in records]
print("finished fits awaiting checks:", unchecked)
now = datetime.datetime.now(datetime.timezone.utc).isoformat()
for cid in unsubmitted:
    marker = ledger.directory / ("fit_%03d.rejected.json" % cid)
    if not marker.exists():
        s.atomic_json(marker, {"utc": now, "args": [], "reason": "DEFERRED 2026-11-22: shape150 closed; 75/100% fits exceed the 7-day limit. Delete this file to re-enable."})
print("deferred never-submitted fits (%d): %s" % (len(unsubmitted), " ".join(map(str, unsubmitted))))
PY

echo; echo "--- one scheduler pass (submits the checks, marks timeouts, refreshes tables)"
python3 "$exp/scheduler.py" control "$exp" --once 2>&1 | grep -vE "^\s*$" | tail -n 25
echo; echo "--- dispatch status"
python3 -c "import json;d=json.load(open('$exp/dispatch_status.json'));print(d['utc']);print(d['statuses']);print('submitted this pass:',d['submitted_this_pass'])"
echo; echo "--- queue"
sleep 5
squeue -u "$USER" -o "%.10i %.45j %.9T %.10M" | grep -E "JOBID|77caaba437" || true
echo "=== END. When the 7 checks have finished (about 1-3 h), rerun 10_shape150_wrapup.sh for the final tables."
