#!/bin/bash
# brms round 4, final candidates (20 Dec 2026). The speed test (105/106) showed that 5 m bin means with mgcv's stationary
# AR(1) (AR_FORM=stat: sigma = SD of each row, corr = ar^(depth gap in m)) is the best brms setup so far: RR-R on all casts
# scored 0.0345 (mgcv 0.029) in 13.9 h, against 0.0375 in 25 h with brms's own AR form, and the date SDs no longer collapse.
# At 1 m the AR form made no difference. On 5 m brms-form fits, 500 + 500 iterations gave the same probabilities as
# 2000 + 2000 (mean difference 0.002), so this fits Gage's two chosen models on all casts at 500 + 500 and 1000 + 1000
# (the longer run for larger effective sample sizes of the final posterior):
#   <model>_final_it500_b5gm_st   all casts, 5 m bin means, stationary AR, 500 + 500
#   <model>_final_it1000_b5gm_st  all casts, 5 m bin means, stationary AR, 1000 + 1000
# 8 threads x 4 chains (32 CPUs) per fit; time limit 4 days; curve draws are saved (full posterior of the Region curves).
# The collate job compares with the speed-test, binned and 1 m runs.
# Options: MODELS (default "RR-R RR-YR"), DRY_ONLY=1, ONE_M_RUN / BINS_RUN / AR_RUN (default: logs/latest_brms4_run.txt /
# _bins_run.txt / _ar_run.txt).
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
one=${ONE_M_RUN:-$(cat logs/latest_brms4_run.txt 2>/dev/null || true)}
bins=${BINS_RUN:-$(cat logs/latest_brms4_bins_run.txt 2>/dev/null || true)}
[ -n "$one" ] && [ -d "$one/subsets" ] || { echo "1 m brms4 run not found (logs/latest_brms4_run.txt; set ONE_M_RUN)"; exit 1; }
[ -n "$bins" ] && [ -d "$bins/results" ] || { echo "binned brms4 run not found (logs/latest_brms4_bins_run.txt; set BINS_RUN)"; exit 1; }
arr=${AR_RUN:-$(cat logs/latest_brms4_ar_run.txt 2>/dev/null || true)}
[ -n "$arr" ] && [ -d "$arr/results" ] || { echo "speed-test run not found (logs/latest_brms4_ar_run.txt; set AR_RUN)"; exit 1; }
models=${MODELS:-"RR-R RR-YR"}
run=$root/brms4/final_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp -r "$one/subsets" "$run/subsets"; cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results SUB_DIR=$run/subsets COMPARE_DIRS='$arr/results $bins/results $one/results' POOL=primary_p100_all BACKEND=cmdstanr CHAINS=4 ADAPT_DELTA=0.95 TREEDEPTH=12 CURVE_DRAWS=400 NREP=5 NEAR_KM='2 5' FAMILY=${FAMILY:-gaussian}"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "compared with: $arr (speed test), $bins (binned) and $one (1 m)"; echo "models:   $models"
cat > "$run/brms4.R" <<'EOF_R'
