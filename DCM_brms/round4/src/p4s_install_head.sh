#!/bin/bash
# brms round 4, stationary-AR speed test (16 Dec 2026). The first binned fits (RR-R and RR-YR, 5 m, 500 + 500) hit the
# maximum tree depth on almost every draw (step size ~0.001; RR-R R-hat 1.06, ESS 48) with ar = 0.997 between 5 m bins,
# i.e. close to a random walk down each cast. brms's ar() treats sigma as the step-to-step (innovation) SD; mgcv, which
# fitted these models cleanly, uses a stationary AR(1): sigma = SD of each row, corr(two rows) = ar^(depth gap in m).
# This fits RR-R with mgcv's form (AR_FORM=stat) and, as a matched check, one brms-form fit:
#   RR-R_f100_it500_b5gm_st   stationary, all casts, 5 m bins, 500 + 500  (vs the finished brms-form RR-R_f100_it500_b5gm, 25 h)
#   RR-R_f25_s1_it500_b5gm_st stationary, 25% of casts (subset 1), 5 m bins, 500 + 500
#   RR-R_f25_s1_it500_b5gm    brms form, same subset and settings (same-day speed comparison)
#   RR-R_f25_s1_it500_st      stationary, 25% of casts (subset 1), every 1 m row, 500 + 500 (is 1 m feasible this way?)
# Same chains, threads and scoring as the binned run (8 threads x 4 chains for 100%, 2 x 4 for 25%); time limit 4 days.
# The collate job compares with the binned and 1 m runs (speed, tree depth, R-hat, ESS, yardstick, typical curves).
# Options: MODELS (default RR-R), DRY_ONLY=1, ONE_M_RUN / BINS_RUN (default: logs/latest_brms4_run.txt / _bins_run.txt).
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
one=${ONE_M_RUN:-$(cat logs/latest_brms4_run.txt 2>/dev/null || true)}
bins=${BINS_RUN:-$(cat logs/latest_brms4_bins_run.txt 2>/dev/null || true)}
[ -n "$one" ] && [ -d "$one/subsets" ] || { echo "1 m brms4 run not found (logs/latest_brms4_run.txt; set ONE_M_RUN)"; exit 1; }
[ -n "$bins" ] && [ -d "$bins/results" ] || { echo "binned brms4 run not found (logs/latest_brms4_bins_run.txt; set BINS_RUN)"; exit 1; }
models=${MODELS:-"RR-R"}
run=$root/brms4/arstat_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp -r "$one/subsets" "$run/subsets"; cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results SUB_DIR=$run/subsets COMPARE_DIRS='$bins/results $one/results' POOL=primary_p100_all BACKEND=cmdstanr CHAINS=4 ADAPT_DELTA=0.95 TREEDEPTH=12 CURVE_DRAWS=400 NREP=5 NEAR_KM='2 5' FAMILY=${FAMILY:-gaussian}"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "compared with: $bins (binned) and $one (1 m)"; echo "models:   $models"
cat > "$run/brms4.R" <<'EOF_R'
