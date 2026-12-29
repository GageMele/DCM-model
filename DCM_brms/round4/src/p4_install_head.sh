#!/bin/bash
# brms round 4 (15 Dec 2026): Bayesian (brms) fits of the simple mgcv winners of rounds 23-25, plus a data-amount and
# run-length test (Gage, 15 Dec). Models (all: sum-coded Region + Region depth curves, Gaussian on log(chl / surface)
# for ALL 1 m rows, residual SD by Region x depth, AR(1) between neighbouring metres of a cast, one random date offset
# anchored at 10 m; no cast effects, no bumps):
#   RR-R   dT and distance (x depth) by Region, date SD by Region      RR-YR  RR-R + Region x year offset
#   RO-R   dT by Region, distance by Ocean, date SD by Region          OO-R   dT and distance by Ocean, date SD by Region
#   RR-O   RR-R with the date SD by Ocean
# Fits (default 60): every model on all 1080 usable casts (primary_p100_all) at 500 + 500, 1000 + 1000 and 2000 + 2000
# warm-up + sampling iterations per chain, and on 75%, 50% and 25% of the casts (3 random subsets each, stratified by
# Region, the same subsets for every model) at 1000 + 1000. 4 chains per fit, threaded AR(1) code (threads per chain
# scale with the data: 8 / 6 / 4 / 2 for 100 / 75 / 50 / 25%, so every chain has a similar load).
# Each fit then scores Gage's in-sample yardstick (P(> 1.5 ... 6x) for a new cast on a new date vs observed, by Region
# x 1 m depth) on its own casts, the casts it did not see and all casts, and saves typical-cast curves (own distance,
# 2 km, 5 km) with peak ratio / depth / FWHM / integrated excess. A collate job then compares everything (tables,
# plots, zip). Nothing runs on the login node: subsets + check via srun, fits as 4 Slurm arrays (one per data
# amount), collate as a job that waits for them. New folder brms4/run_<UTC>; reuses the brms round-1 environment.
# Options: MODELS="..." (subset of the 5), ITERS="500 1000 2000" (100% run lengths), FRACS="75 50 25", SEEDS="1 2 3",
# SUB_ITER=1000 (subset run length), FAMILY=gaussian (or student), DRY_ONLY=1 (check, submit nothing).
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
models=${MODELS:-"RR-R RR-YR RO-R OO-R RR-O"}; iters=${ITERS:-"500 1000 2000"}; fracs=${FRACS:-"75 50 25"}; seeds=${SEEDS:-"1 2 3"}; subit=${SUB_ITER:-1000}
run=$root/brms4/run_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs" "$run/subsets"
cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results SUB_DIR=$run/subsets POOL=primary_p100_all BACKEND=cmdstanr CHAINS=4 ADAPT_DELTA=0.95 TREEDEPTH=12 CURVE_DRAWS=400 NREP=5 NEAR_KM='2 5' FAMILY=${FAMILY:-gaussian}"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "models:   $models"; echo "100% run lengths (warm-up = sampling): $iters; subsets: $fracs% x seeds $seeds at $subit + $subit"
cat > "$run/brms4.R" <<'EOF_R'
