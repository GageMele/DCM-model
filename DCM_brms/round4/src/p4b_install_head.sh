#!/bin/bash
# brms round 4, binned copy (15 Dec 2026). Gage: is the speed-up from binning / averaging the depth rows worth it?
# Exactly the 1 m campaign of 98_brms4.sh (5 models x 100% at 500+500 / 1000+1000 / 2000+2000, and 75 / 50 / 25% of
# the casts x 3 subsets at 1000+1000; the SAME cast subsets, copied from the 1 m run), fitted to each cast's 5 m and
# 10 m depth bins: log(chl / surface) of a bin = mean of its 1 m rows' log ratios (geometric-mean ratio), dT and
# distance averaged, depth = mean depth (BIN_HOW=gmean). Plus, as a check of the averaging, the bin-centre 1 m row
# (thinning, BIN_HOW=mid; mgcv round 22 found averaged bins make the surface too narrow, centre rows did not) for the
# 100% fits at 1000+1000. Same chains, threads, memory and time limit as the 1 m fits, so wall time compares directly.
# Every score and curve is still computed on the 1 m data (AR(1) converted to one metre). The collate job compares
# with the 1 m run (speed-up, CPU hours, yardstick, change from the 1 m reference fit). 130 fits by default.
# Options: WIDTHS="5 10", MID=1 (bin-centre fits; 0 = none), MODELS, ITERS, FRACS, SEEDS, SUB_ITER (as 98_brms4.sh),
# ONE_M_RUN=<1 m run folder> (default: logs/latest_brms4_run.txt), DRY_ONLY=1.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms1_run.txt)
[ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms round-1 run folder not found ($src)"; exit 1; }
one=${ONE_M_RUN:-$(cat logs/latest_brms4_run.txt 2>/dev/null || true)}
[ -n "$one" ] && [ -d "$one/subsets" ] || { echo "1 m brms4 run not found (logs/latest_brms4_run.txt; set ONE_M_RUN)"; exit 1; }
models=${MODELS:-"RR-R RR-YR RO-R OO-R RR-O"}; iters=${ITERS:-"500 1000 2000"}; fracs=${FRACS:-"75 50 25"}; seeds=${SEEDS:-"1 2 3"}; subit=${SUB_ITER:-1000}
widths=${WIDTHS:-"5 10"}; mid=${MID:-1}
run=$root/brms4/bins_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp -r "$one/subsets" "$run/subsets"; cp "$src/ibex_environment.sh" "$run/"
{ grep -v "^export BACKEND" "$src/settings.sh"; echo "export OUT_DIR=$run/results SUB_DIR=$run/subsets COMPARE_DIRS=$one/results POOL=primary_p100_all BACKEND=cmdstanr CHAINS=4 ADAPT_DELTA=0.95 TREEDEPTH=12 CURVE_DRAWS=400 NREP=5 NEAR_KM='2 5' FAMILY=${FAMILY:-gaussian}"; } > "$run/settings.sh"
echo "run dir:  $run"; echo "1 m run:  $one (subsets copied; compared in collate)"; echo "models:   $models"; echo "bin widths: $widths m (mean log ratio per bin)$([ "$mid" = 1 ] && echo "; bin-centre rows for the 100% fits at 1000 + 1000" || true)"
cat > "$run/brms4.R" <<'EOF_R'
