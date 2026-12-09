#!/usr/bin/env Rscript
# =====================================================================================================================
# Boosted-tree covariate benchmark (9 Dec 2026), scripts 73_trees.sh / 74_trees_status.sh.
#
# Question: do the covariates of the reference model B (round 15 / round 17 B: Region depth curves, dT by Ocean,
# log10 distance by Ocean, date and cast random profiles, AR(1)) capture the predictable signal in
# y = log(chl / surface chl), or is there structure B misses, either (a) in the form of B (interactions or shapes
# that B's additive smooths cannot make from the same covariates) or (b) in covariates B does not use at all?
#
# Design. Gradient-boosted trees (xgboost) are flexible enough to find interactions and odd shapes on their own, so
# they serve as a diagnostic benchmark, not as a replacement for the Bayesian model:
#   T0  the covariates of B only (Region, depth, dT, log10 distance). No cast, date or cruise IDs.
#       T0 clearly better than B  -> B's functional form misses structure that its own covariates hold.
#       T0 about equal to B       -> B's form already extracts what those covariates offer.
#   T1  T0 + physical profile covariates from the CTD (surface temperature, temperature, MLD, thermal stratification
#       and thermocline depth, salinity and buoyancy frequency N2 where the Pacific casts have them)
#   T2  T1 + time and place (year, day of year, ENSO, latitude, longitude)
#   T3  T2 + log10 surface chl (observable from satellites, but it is the denominator of the response, so part of
#       any gain can be regression to the mean of a noisy surface value)
#   T4  T3 + dissolved oxygen (a co-response of the biology, not a driver: a gain here says DO tracks the DCM,
#       not that DO causes it)
#   Tk clearly better than T(k-1) -> the new block holds signal; SHAP values say which covariate.
#
# Folds: exactly those of round 17 (r17.R, md5 781a300dc48561a00a0c1522593269c4): pool primary_p100_all after the
# features + temperature join (1080 casts), 5 folds stratified by Region, two schemes:
#   date    whole dates held out (seed 1001); other dates of the same cruise stay in training
#   cruise  whole cruise visits held out where a Region has >= 2 visits, else dates (seed 2001)
# The data preparation and fold code below are copied verbatim from r17.R, so the folds are identical.
# Note: year and day of year (T2) can stand in for a cruise when other dates of that cruise are in training (date
# folds); the cruise folds are the honest test of whether time / ENSO carry signal beyond the cruise itself.
#
# B is refitted on each fold with the r17.R code (same fit, scoring the held-out rows as new casts, i.e. date and
# cast effects integrated out: mean mu, sd = sqrt(random-effect variance + residual variance)), because round 17 did
# not save row-level predictions. Both models are then scored with the same pointwise metrics:
#   rows    RMSE / MAE / bias of the log ratio, 50/80/90% interval coverage and width, pinball (quantile) loss at
#           5/10/25/50/75/90/95% (a proper score, the average approximates CRPS)
#   casts   error of the per-cast DCM: peak ratio (log), peak depth, integrated excess, from the predicted mean
#           profile against the observed profile (both smoothed +-2 m as in r17 dcm_metrics)
#   cruises per cruise visit: observed vs predicted median peak (the high Pacific cruises of the 8-9 Dec CV)
# Tree intervals: multi-quantile xgboost (objective reg:quantileerror; Koenker & Bassett 1978 loss), raw and after
# split conformalized quantile regression (CQR; Romano, Patterson & Candes 2019, NeurIPS) with a per-Ocean
# correction from an inner hold-out of whole dates / cruise visits of the training fold.
# Explanation: SHAP values (TreeSHAP, Lundberg et al. 2020, Nature Machine Intelligence 2:56-67) on held-out rows of
# every fold, and on a full-data fit per tier with SHAP dependence tables / plots (the partial-dependence view).
#
# MODE  audit    feature coverage, fold check (same counts as the round 17 audit), xgboost version; nothing fitted
#       tree     one tree task: SLURM_ARRAY_TASK_ID in 0 .. (tiers x 2 x K + tiers - 1); the last block of tasks
#                (one per tier) are the full-data explanation fits
#       b        one B refit: SLURM_ARRAY_TASK_ID in 0 .. 2K-1 (date folds 1-K, then cruise folds 1-K)
#       combine  all tables and plots from whatever has finished
# Settings: DATA_DIR, CTD_INPUT, OUT_DIR, NTHREADS, MODE, CV_POOL, CV_K (5), TIERS (T0,T1,T2,T3,T4), XGB_ETA (0.05),
#           XGB_DEPTHS (4,6,8), XGB_MAXROUNDS (4000), SHAP_ROWS (40000).
# =====================================================================================================================
