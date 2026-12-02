#!/bin/bash
# slope75: the best new formula from large75 (lognormal half-shift + date slope + sigma tied
# to depth below the MLD; large75 cases 4/9) on 75% of the casts, raw rows, scored on the
# usual validation + reserve casts. adapt_delta 0.99 (the 20% fits had 18-19 divergences),
# 32 CPUs, 192 GB, 1000 + 2000 draws per chain, 14-day limit. One fit.
# Creates and launches a NEW experiment with the large75 code (same models.R and scoring);
# data are shape150's frozen files (symlinked, read-only). Touches no other campaign.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_large75_experiment.txt)
data=$(readlink -f "$src/data")
stamp=$(date -u +%Y%m%dT%H%M%SZ)
exp="$root/experiments/slope75_${stamp}_$$"
echo; echo "data:           $data"; echo "code from:      $src"; echo "new experiment: $exp"
for f in primary_p75_frozen.rds primary_p75_frozen_training_audit.rds primary_validation.rds primary_reserve.rds; do
  [ -f "$data/$f" ] || { echo "missing $data/$f; nothing created"; exit 1; }
done
mkdir -p "$exp/logs" "$exp/scheduler" "$exp/runs"
for f in common.R data.R models.R 02_fit_case.R 03_check_case.R 04_collect_results.R scoring.R preflight.R \
         onset_metrics.R profile_helpers.R scheduler.py worker.slurm ibex_environment.sh scaling.rds region_levels.rds reuse_source.txt; do
  cp "$src/$f" "$exp/$f"
done
ln -s "$data" "$exp/data"
cat > "$exp/cases.tsv" <<'EOF_SLOPE75'
case_id	label	block	equation	subset	fraction	split	dataset_id	selection	selection_seed	prior	mode	variance	family	cast	autocor	depth_max	k_depth	k_mld	k_distance	k_profile	chains	cores	threads	cpus	memory_gb	iter	warmup	samples	adapt_delta	treedepth	seed	refresh	evaluation_role	fit_days	priority	equation_reference_case	settings_reference_case	groups	source_run
1	S001_ln_half_dateslope_sigmamld_p75	slope_sigma_p75	half	p75	0.75	primary	primary_p75_frozen	frozen	0	custom_z	posterior	region_depth_mld	lognormal	none	none	150	7	4	5	uniform	4	4	8	32	192	3000	1000	2000	0.99	14	1234	100	heldout	14	1	1	1	date_slope	NA
EOF_SLOPE75
(cd "$exp" && md5sum -c --quiet) <<'SUMS' || { echo "embedded cases.tsv corrupted; nothing submitted"; exit 1; }
c666b74a56314301184b35ff7f14d392  cases.tsv
SUMS
grep -q 'date_slope=c("(1+depth_hm|Ocean:Region:date)"' "$exp/models.R" && grep -q 'region_depth_mld=sigma~0+Region+s(depth_mld' "$exp/models.R" \
  || { echo "large75 models.R lacks the date-slope / sigma-MLD options; nothing submitted"; exit 1; }

echo '{"max_active": 4, "max_cpus": 64}' > "$exp/dispatch_limits.json"
python3 - "$exp" "$src" <<'PY'
import json, sys, hashlib, datetime
from pathlib import Path
exp, src = Path(sys.argv[1]), Path(sys.argv[2])
meta = json.loads((src / "campaign.json").read_text())
digest = hashlib.sha256(b"".join((exp / f).read_bytes() for f in ["models.R", "02_fit_case.R", "scoring.R", "cases.tsv"])).hexdigest()
meta.update(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            token=hashlib.sha256(str(exp).encode()).hexdigest()[:10], package_sha256="slope75-" + digest)
(exp / "campaign.json").write_text(json.dumps(meta, indent=2) + "\n")
print("token", meta["token"], "| fit time limit", meta["fit_time"], "| check time limit", meta["check_time"])
PY

echo; echo "=== preflight (builds the Stan code; no sampling; a few minutes)"
source "$exp/ibex_environment.sh"
if ! Rscript --vanilla "$exp/preflight.R" "$exp"; then
  echo "PREFLIGHT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
date -u +%FT%TZ > "$exp/PREPARATION_COMPLETE.txt"
echo "$exp" > logs/latest_slope75_experiment.txt

echo; echo "=== submitting controller"
python3 - "$exp" <<'PY'
import sys
sys.path.insert(0, sys.argv[1])
import scheduler as s
ledger = s.Ledger(sys.argv[1])
print("controller job", ledger.ensure("controller_001", s.job_args(ledger, "controller")))
PY
sleep 5
tok=$(python3 -c "import json;print(json.load(open('$exp/campaign.json'))['token'])")
squeue -u "${USER:-$(whoami)}" -o "%.10i %.45j %.9T %.10M %.6C" | grep -E "JOBID|$tok" || true
echo "=== END. The controller submits the fit within a few minutes. Status: bash 13_status_large75.sh does not cover it;"
echo "    use: cat $exp/runs/case_001/test_summary.csv once it is checked, or ask Claude for a status line."
