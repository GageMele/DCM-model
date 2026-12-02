#!/bin/bash
# cast20: the best model so far (Student-t on log(ratio), half-shift, date slope, sigma tied
# to depth below the MLD) plus a random offset and depth slope for every cast,
# (1+depth_hm||cast_key), so the ~140 rows of one profile stop counting as independent data.
# Three fits: 20% seen dates, 20% unseen dates (16 CPUs, 1000 + 2000 draws), 40% seen dates
# (40 CPUs, 1000 + 1000). adapt_delta 0.99. Joint per-date validation elpd integrates each new
# cast's effect by adaptive Gauss-Hermite quadrature (checked against exact grid integration).
# Creates and launches a NEW experiment with the family20 code; data are shape150's frozen
# files (symlinked, read-only). Touches no other campaign.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
stamp=$(date -u +%Y%m%dT%H%M%SZ)
exp="$root/experiments/cast20_${stamp}_$$"
echo; echo "data:           $data"; echo "code from:      $src"; echo "new experiment: $exp"
for f in primary_p20_frozen.rds primary_p20_frozen_training_audit.rds date_blocked_p20_repeat_20261022.rds primary_p40_frozen.rds primary_p40_frozen_training_audit.rds primary_validation.rds primary_reserve.rds; do
  [ -f "$data/$f" ] || { echo "missing $data/$f; nothing created"; exit 1; }
done
mkdir -p "$exp/logs" "$exp/scheduler" "$exp/runs"
for f in common.R data.R models.R 02_fit_case.R 03_check_case.R 04_collect_results.R scoring.R preflight.R \
         onset_metrics.R profile_helpers.R scheduler.py worker.slurm ibex_environment.sh scaling.rds region_levels.rds reuse_source.txt; do
  cp "$src/$f" "$exp/$f"
done
ln -s "$data" "$exp/data"
cat > "$exp/cases.tsv" <<'EOF_CAST20'
case_id	label	block	equation	subset	fraction	split	dataset_id	selection	selection_seed	prior	mode	variance	family	cast	autocor	depth_max	k_depth	k_mld	k_distance	k_profile	chains	cores	threads	cpus	memory_gb	iter	warmup	samples	adapt_delta	treedepth	seed	refresh	evaluation_role	fit_days	priority	equation_reference_case	settings_reference_case	groups	source_run
1	K001_t_log_half_dateslope_cast_sigmamld_p20	cast_effect	half	p20	0.2	primary	primary_p20_frozen	frozen	0	custom_z	posterior	region_depth_mld	student_log	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	1	1	date_slope_cast	NA
2	K002_t_log_half_dateslope_cast_sigmamld_db20	cast_effect	half	p20	0.2	date_blocked	date_blocked_p20_repeat_20261022	repeat	20261022	custom_z	posterior	region_depth_mld	student_log	none	none	150	7	4	5	uniform	4	4	4	16	96	3000	1000	2000	0.99	14	1234	100	heldout	14	1	2	2	date_slope_cast	NA
3	K003_t_log_half_dateslope_cast_sigmamld_p40	cast_effect	half	p40	0.4	primary	primary_p40_frozen	frozen	0	custom_z	posterior	region_depth_mld	student_log	none	none	150	7	4	5	uniform	4	4	10	40	160	2000	1000	1000	0.99	14	1234	100	heldout	14	1	3	3	date_slope_cast	NA
EOF_CAST20
cat > "$exp/models_cast_addon.R" <<'EOF_ADDON'

# ---- cast20 additions -------------------------------------------------------------------
# Each cast gets its own random offset and depth slope (uncorrelated), so rows of one
# profile are no longer treated as independent pieces of information about the date curve.
has_cast_effect <- function(case)identical(case$groups,"date_slope_cast")
cast_base_re <- function(case)~(1+depth_hm|Ocean:Region:date)+(1|Ocean:Region:enso)
# Nodes and weights of n-point Gauss-Hermite quadrature for a standard normal (Golub-Welsch).
gauss_hermite_normal <- function(n){J<-matrix(0,n,n);o<-sqrt(seq_len(n-1));J[cbind(1:(n-1),2:n)]<-o;J[cbind(2:n,1:(n-1))]<-o
  e<-eigen(J,symmetric=TRUE);list(x=e$values,w=e$vectors[1,]^2)}
# Held-out joint log predictive density of a group of new casts, per posterior draw, with each
# cast's offset and depth slope integrated out by adaptive Gauss-Hermite quadrature: for every
# draw the 7 x 7 grid is centred and scaled on that cast's conditional mode (a few IRLS steps
# for the Student-t likelihood). One Monte Carlo draw of the cast effect per posterior draw (the
# usual sample_new_levels route) badly underestimates the joint density of ~140 correlated rows.
# Returns a vector over draws: sum over the group's casts of log p(cast rows | draw), on the
# chl_norm scale (Student-t on log(ratio) plus the -log(ratio) Jacobian).
cast_marginal_joint <- function(fit,case,g,ids,mode,n_nodes=7L) {
  stopifnot(case$family=="student_log")
  re<-if(mode=="conditional")cast_base_re(case) else NA
  common<-list(object=fit,newdata=g,draw_ids=ids,re_formula=re,allow_new_levels=TRUE,sample_new_levels="gaussian")
  mu<-do.call(brms::posterior_linpred,c(common,list(dpar="mu")))
  sig<-do.call(brms::posterior_linpred,c(common,list(dpar="sigma",transform=TRUE)))
  dr<-posterior::as_draws_matrix(fit)
  nu<-as.numeric(dr[ids,"nu"]);s0<-as.numeric(dr[ids,"sd_cast_key__Intercept"]);s1<-as.numeric(dr[ids,"sd_cast_key__depth_hm"])
  gh<-gauss_hermite_normal(n_nodes);key<-as.character(g$cast_key)
  total<-numeric(length(ids))
  for(k in unique(key)) {
    r<-which(key==k);z<-matrix(g$depth_hm[r],length(ids),length(r),byrow=TRUE)
    res<-matrix(g$log_ratio[r],length(ids),length(r),byrow=TRUE)-mu[,r,drop=FALSE];s<-sig[,r,drop=FALSE]
    b0<-b1<-numeric(length(ids))
    for(it in 1:6) {   # IRLS for the conditional mode of (b0, b1) under the Student-t likelihood
      e<-(res-b0-b1*z)/s;w<-(nu+1)/(nu+e^2)/s^2
      a11<-rowSums(w)+1/s0^2;a12<-rowSums(w*z);a22<-rowSums(w*z^2)+1/s1^2
      c1<-rowSums(w*res);c2<-rowSums(w*z*res);det<-a11*a22-a12^2
      b0<-(a22*c1-a12*c2)/det;b1<-(a11*c2-a12*c1)/det
    }
    # Curvature at the mode (expected-information form) -> Cholesky factor of its inverse.
    v11<-a22/det;v12<- -a12/det;v22<-a11/det
    l11<-sqrt(v11);l21<-v12/l11;l22<-sqrt(pmax(v22-l21^2,1e-300))
    lw<-matrix(NA_real_,length(ids),n_nodes^2);col<-0
    for(i in seq_len(n_nodes))for(j in seq_len(n_nodes)) {
      c0<-b0+l11*gh$x[i];c1_<-b1+l21*gh$x[i]+l22*gh$x[j];col<-col+1
      e<-(res-c0-c1_*z)/s
      lw[,col]<-rowSums(dt(e,df=nu,log=TRUE)-log(s))+dnorm(c0,0,s0,log=TRUE)+dnorm(c1_,0,s1,log=TRUE)+
        log(gh$w[i])+log(gh$w[j])-dnorm(gh$x[i],log=TRUE)-dnorm(gh$x[j],log=TRUE)
    }
    mx<-apply(lw,1,max)
    total<-total+mx+log(rowSums(exp(lw-mx)))+log(l11*l22)-sum(log(g$ratio[r]))
  }
  total
}
EOF_ADDON
(cd "$exp" && md5sum -c --quiet) <<'SUMS' || { echo "embedded files corrupted (bad download/upload?); nothing submitted"; exit 1; }
f6055b43b713e39741605d7b0e65f693  cases.tsv
aa6399ce126e81b9e959982f58dff4a8  models_cast_addon.R
SUMS

# This campaign's copies only: models.R gets the per-cast group option and the cast-marginal
# scoring helper; scoring.R uses that helper for the joint per-date elpd of cast-effect fits.
python3 - "$exp" <<'PY2'
import sys
from pathlib import Path
exp = Path(sys.argv[1])
m = (exp / "models.R").read_text()
old = '  stop("Unknown groups: ",case$groups))'
assert m.count(old) == 1, "models.R differs from the expected version; nothing submitted"
m = m.replace(old, '  # Per-cast random offset and depth slope on top of the date slope (cast20).\n'
  '  date_slope_cast=c("(1+depth_hm|Ocean:Region:date)","(1|Ocean:Region:enso)","(1+depth_hm||cast_key)"),\n' + old)
m += (exp / "models_cast_addon.R").read_text()
(exp / "models.R").write_text(m)
sc = (exp / "scoring.R").read_text()
old = "rows=nrow(g),casts=length(unique(g$cast_key)),elpd_joint=lme(rowSums(ll)),lpd_rows"
assert sc.count(old) == 1 and "chl_norm_loglik(case,ll,g)" in sc, "scoring.R differs from the expected version; nothing submitted"
sc = sc.replace(old, "rows=nrow(g),casts=length(unique(g$cast_key)),"
  "elpd_joint=lme(if(has_cast_effect(case))cast_marginal_joint(fit,case,g,ids,mode) else rowSums(ll)),lpd_rows")
(exp / "scoring.R").write_text(sc)
print("models.R and scoring.R patched (per-cast effects; cast-marginal joint elpd)")
PY2
grep -q 'date_slope=c("(1+depth_hm|Ocean:Region:date)"' "$exp/models.R" && grep -q 'region_depth_mld=sigma~0+Region+s(depth_mld' "$exp/models.R" \
  && grep -q 'student_log=brms::student()' "$exp/models.R" && grep -q 'chl_norm_loglik(case,ll,g)' "$exp/scoring.R" \
  || { echo "family20 code lacks the date-slope / sigma-MLD / family options; nothing submitted"; exit 1; }

echo '{"max_active": 3, "max_cpus": 72}' > "$exp/dispatch_limits.json"
python3 - "$exp" "$src" <<'PY'
import json, sys, hashlib, datetime
from pathlib import Path
exp, src = Path(sys.argv[1]), Path(sys.argv[2])
meta = json.loads((src / "campaign.json").read_text())
digest = hashlib.sha256(b"".join((exp / f).read_bytes() for f in ["models.R", "02_fit_case.R", "scoring.R", "cases.tsv"])).hexdigest()
meta.update(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            token=hashlib.sha256(str(exp).encode()).hexdigest()[:10], package_sha256="cast20-" + digest)
(exp / "campaign.json").write_text(json.dumps(meta, indent=2) + "\n")
print("token", meta["token"], "| fit time limit", meta["fit_time"], "| check time limit", meta["check_time"])
PY

echo; echo "=== preflight (builds the Stan code; no sampling; a few minutes)"
source "$exp/ibex_environment.sh"
if ! Rscript --vanilla "$exp/preflight.R" "$exp"; then
  echo "PREFLIGHT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
date -u +%FT%TZ > "$exp/PREPARATION_COMPLETE.txt"
echo "$exp" > logs/latest_cast20_experiment.txt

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
echo "=== END. The controller submits the 3 fits within a few minutes. Status: bash 13_status_large75.sh (covers cast20)."
