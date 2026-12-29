#!/bin/bash
# brms round 3 (9 Dec; round 2 code of 6 Dec): the continuous model of chl / surface chl on ALL 1 m rows (no bins).
# Student-t on log(chl_norm + 1), sigma by Region and depth, AR(1) residuals within each cast,
# Region curves + dT and distance by Ocean + date and cast random depth profiles (6 anchored bumps,
# SDs by Region: the round 14 winner G4r; round 15 showed MLD adds nothing), with the Pacific / Equatorial date
# profiles following an AR(1) over calendar day (range 7 days; mgcv round 19 model BH7, +812 elpd over G4r and +217
# over the cruise model in 5-fold date cross-validation). No cruise effect. (brms2.R header.)
# Fits on 75% of casts, scores the 216 held-out casts (whole-profile elpd, 50% / 90% interval
# coverage, surface fit, P(> 10x / 20x)), then saves the full posterior of the curves (typical cast,
# P(chl / surface > k) for k = 1.1x ... 50x, predictive quantiles) by Region x 1 m depth, at own
# distance and at 2 km. One Slurm job per model: 40 CPUs (4 chains x 10 threads), 192 GB, up to
# 14 days. brms cannot thread AR(1) models, so the threaded AR(1) code (src/p_thread.R) is used: same
# model and log density as brms. Speed test (8 Dec, 114,136 rows): 10 threads per chain is 4.2x faster
# than plain brms with one core per chain (76 vs 320 s per 1000 gradient steps). New folder brms3/run_<UTC>; reuses the environment of the brms round-1 run.
# Options: MODELS="C1 C2" (C1 Student-t + AR(1), C2 Gaussian + AR(1), C3 Student-t without AR(1)); FINAL=1 fits all casts instead
# (no held-out scoring); DRY_ONLY=1 checks without submitting.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
models=${MODELS:-"C1 C2"}; final=${FINAL:-0}
run=$root/brms3/run_$(date -u +%Y%m%dT%H%M%SZ)$([ "$final" = 1 ] && echo _final || true); mkdir -p "$run/logs"
cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results FINAL=$final BACKEND=cmdstanr CHAINS=4 THREADS=10 ITER=2000 WARMUP=1000 ADAPT_DELTA=0.95 TREEDEPTH=12 SCORE_DRAWS=400 CURVE_DRAWS=400 NREP=5 NEAR_KM=2"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "models:   $models  (FINAL=$final)"
cat > "$run/brms2.R" <<'EOF_R'
