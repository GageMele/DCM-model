#!/bin/bash
# 104_brms4_postfix.sh (16 Dec 2026): fixes the binned brms fits' simulated profiles and reruns their post step.
# Bug: for 5 m / 10 m bins, brms's AR(1) sigma is the innovation SD per bin step, but the post step simulated
# per metre with that same sigma (only the AR coefficient was converted), so simulated casts were ~sqrt(bin width)
# too wide and the in-sample yardstick was far too high. Fix: sigma_1m = sigma_bin x sqrt((1 - phi_1m^2) / (1 - phi_bin^2)).
# Typical curves (peak ratio, depth, FWHM) were not affected. 1 m fits are not affected (factor 1).
# What this does (login node: file copies and sbatch only; the post steps run on compute nodes):
#  1. installs the fixed brms4.R in the binned run folder (atomic rename: running fits keep reading the old copy);
#     fits that start from now on use the fixed script; the old copy is kept as brms4_v1.R
#  2. submits MODE=post (2 CPUs, 64 GB, 4 h) for every binned fit that has finished fitting
#     whose scores came from the old script: its fit job started before the fix was installed and no post rerun has
#     finished since (18 Dec: reruns only those; run it again whenever more of the early-started fits finish)
#  19 Dec: a finished post rerun now counts by its "post done" line alone, and the fit start comes from R's own time stamp
# DRY=1 bash 104_brms4_postfix.sh: only lists what would be rerun; add WHY=1 to see why each fit counts as stale
set -e
root=/ibex/user/meleg/DCM_MODEL; cd "$root"
run=$(cat logs/latest_brms4_bins_run.txt) || { echo "no binned brms4 run recorded"; exit 1; }
echo "binned run: $run"
cat > "$run/brms4.R.new" <<'EOF_R'
