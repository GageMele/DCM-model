#!/bin/bash
# combo20: the two best new likelihood families from family20 (Student-t on log(ratio), gamma
# on ratio) combined with the best new structure from large75 (date slope + sigma tied to depth
# below the MLD; large75 cases 4/9). 20% of the casts, seen dates (primary) and unseen dates
# (date-blocked), adapt_delta 0.99, 16 CPUs, 96 GB, 1000 + 2000 draws per chain. Four fits.
# Creates and launches a NEW experiment with the family20 code (its models.R with the family
# helpers and its patched scoring.R); data are shape150's frozen files (symlinked, read-only).
# Touches no other campaign.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
stamp=$(date -u +%Y%m%dT%H%M%SZ)
exp="$root/experiments/combo20_${stamp}_$$"
echo; echo "data:           $data"; echo "code from:      $src"; echo "new experiment: $exp"
for f in primary_p20_frozen.rds primary_p20_frozen_training_audit.rds date_blocked_p20_repeat_20261022.rds primary_validation.rds primary_reserve.rds; do
  [ -f "$data/$f" ] || { echo "missing $data/$f; nothing created"; exit 1; }
done
mkdir -p "$exp/logs" "$exp/scheduler" "$exp/runs"
for f in common.R data.R models.R 02_fit_case.R 03_check_case.R 04_collect_results.R scoring.R preflight.R \
         onset_metrics.R profile_helpers.R scheduler.py worker.slurm ibex_environment.sh scaling.rds region_levels.rds reuse_source.txt; do
  cp "$src/$f" "$exp/$f"
done
ln -s "$data" "$exp/data"
cat > "$exp/cases.tsv" <<'EOF_COMBO20'
case_id	label	block	equation	subset	fraction	split	dataset_id	selection	selection_seed	prior	mode	variance	family	cast	autocor	depth_max	k_depth	k_mld	k_distance	k_profile	chains	cores	threads	cpus	memory_gb	iter	warmup	samples	adapt_delta	treedepth	seed	refresh	evaluation_role	fit_days	priority	equation_reference_case	settings_reference_case	groups	source_run
1	C001_t_log_half_dateslope_sigmamld_p20	combo_family_slope_sigma	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region_depth_mld	student_log	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	1	1	date_slope	NA
2	C002_t_log_half_dateslope_sigmamld_db20	combo_family_slope_sigma	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region_depth_mld	student_log	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	2	2	date_slope	NA
3	C003_gamma_half_dateslope_sigmamld_p20	combo_family_slope_sigma	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region_depth_mld	gamma	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	3	3	date_slope	NA
4	C004_gamma_half_dateslope_sigmamld_db20	combo_family_slope_sigma	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region_depth_mld	gamma	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	4	4	date_slope	NA
EOF_COMBO20
(cd "$exp" && md5sum -c --quiet) <<'SUMS' || { echo "embedded cases.tsv corrupted; nothing submitted"; exit 1; }
63f46f0aeeb4e2c3cb6778d7f8c33085  cases.tsv
SUMS
grep -q 'date_slope=c("(1+depth_hm|Ocean:Region:date)"' "$exp/models.R" && grep -q 'region_depth_mld=sigma~0+Region+s(depth_mld' "$exp/models.R" \
  && grep -q 'student_log=brms::student()' "$exp/models.R" && grep -q 'chl_norm_loglik(case,ll,g)' "$exp/scoring.R" \
  || { echo "family20 code lacks the date-slope / sigma-MLD / family options; nothing submitted"; exit 1; }

echo '{"max_active": 4, "max_cpus": 64}' > "$exp/dispatch_limits.json"
python3 - "$exp" "$src" <<'PY'
import json, sys, hashlib, datetime
from pathlib import Path
exp, src = Path(sys.argv[1]), Path(sys.argv[2])
meta = json.loads((src / "campaign.json").read_text())
digest = hashlib.sha256(b"".join((exp / f).read_bytes() for f in ["models.R", "02_fit_case.R", "scoring.R", "cases.tsv"])).hexdigest()
meta.update(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            token=hashlib.sha256(str(exp).encode()).hexdigest()[:10], package_sha256="combo20-" + digest)
(exp / "campaign.json").write_text(json.dumps(meta, indent=2) + "\n")
print("token", meta["token"], "| fit time limit", meta["fit_time"], "| check time limit", meta["check_time"])
PY

echo; echo "=== preflight (builds the Stan code; no sampling; a few minutes)"
source "$exp/ibex_environment.sh"
if ! Rscript --vanilla "$exp/preflight.R" "$exp"; then
  echo "PREFLIGHT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
date -u +%FT%TZ > "$exp/PREPARATION_COMPLETE.txt"
echo "$exp" > logs/latest_combo20_experiment.txt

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
echo "=== END. The controller submits the 4 fits within a few minutes. Status: bash 13_status_large75.sh (covers combo20)."
