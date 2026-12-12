#!/bin/bash
# brms speed test (7 Dec): how many CPUs per brms job, and in what setup, before the long brms round 2 fits.
# brms cannot split one chain over threads for a model with AR(1) residuals, so two setups are timed on the
# real model (C1: Student-t + AR(1), 6-bump effects with SDs by Region, ALL 1 m rows of the 75% training casts):
#   plain  plain brms, 4 chains on 4 CPUs (one core per chain)
#   tN     our threaded AR(1) code, 4 chains x N threads (N = 1, 2, 4, 8, 10 -> 4 ... 40 CPUs); same model and
#          log density as brms, the draws go back into a normal brmsfit
# Each job is one Slurm job on one node (a Stan chain cannot span nodes) with a short run: WARMUP=75, ITER=125
# (50 kept draws), TREEDEPTH=10. It records seconds per 1000 gradient evaluations (leapfrog steps) in the
# sampling phase, which does not depend on how long the chains run, and the node's CPU model.
# Nothing is saved except timings. New folder brms2/bench_<UTC>; reuses the environment of the brms round-1 run.
# Options: SETUPS="plain t1 t2 t4 t8 t10", MODELS="C1", WARMUP, ITER, TREEDEPTH; DRY_ONLY=1 checks without submitting.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
models=${MODELS:-C1}; setups=${SETUPS:-"plain t1 t2 t4 t8 t10"}
run=$root/brms2/bench_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results FINAL=0 BACKEND=cmdstanr CHAINS=4 ITER=${ITER:-125} WARMUP=${WARMUP:-75} ADAPT_DELTA=0.95 TREEDEPTH=${TREEDEPTH:-10} BENCH=1"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "models:   $models"; echo "setups:   $setups"
cat > "$run/brms2.R" <<'EOF_R'
