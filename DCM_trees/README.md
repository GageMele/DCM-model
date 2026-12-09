# Boosted-tree covariate benchmark (9 Dec 2026)

Diagnostic for the DCM enhancement model: do the covariates of model B (Region depth curves, dT by Ocean,
log10 distance by Ocean, date and cast random profiles, AR(1)) capture the predictable signal in
log(chl / surface chl), or does B miss structure? It is not a replacement for the Bayesian model.

| tier | covariates (cumulative; no cast, date or cruise IDs) | a clear gain over the previous tier means |
|---|---|---|
| T0 | Region, depth, dT, log10 distance (= B's covariates) | vs B: B's functional form misses structure in its own covariates |
| T1 | + surface T, T, MLD, depth - MLD, thermal stratification, thermocline depth, dT at 150 m; Pacific only: surface salinity, dS, N2, pycnocline depth | physical profile covariates hold signal |
| T2 | + year, day of year, ENSO, latitude, longitude | time / place signal (date folds: may stand in for the cruise; cruise folds are the honest test) |
| T3 | + log10 surface chl | surface chl predicts the ratio (part may be regression to the mean) |
| T4 | + dissolved oxygen | DO tracks the DCM (co-response, not a driver) |

Folds are exactly those of mgcv round 17 (`DCM_mgcv/round17/r17.R`, copied verbatim): pool `primary_p100_all`,
date folds (seed 1001) and whole-cruise folds (seed 2001), 5 each. B is refitted per fold with the same code. All
models are scored with the same pointwise metrics (RMSE, pinball loss, interval coverage, per-cast DCM peak / depth /
excess error, per-cruise peaks). Tree intervals: multi-quantile xgboost plus split conformalized quantile regression
(Romano, Patterson & Candès 2019). Explanation: TreeSHAP (Lundberg et al. 2020, *Nat. Mach. Intell.* 2:56-67).

Files: `73_trees.sh` (installer with `trees.R` embedded; installs xgboost if missing, audit and fold check in srun,
then Slurm arrays and a combine job), `74_trees_status.sh` (progress; `PARTIAL=1` combines what has finished),
`src/` (parts; `R17=../../DCM_mgcv/round17/r17.R bash src/assemble.sh` rebuilds `trees.R` and `73_trees.sh`;
`make_mock.R` writes the synthetic data used for the local end-to-end test).

## Drop-one / add-one test (`77_trees_ablation.sh`, `78_trees_ablation_status.sh`)

Importance scores share credit among correlated covariates (Strobl et al. 2008, *BMC Bioinformatics* 9:307), so they
cannot show that a covariate adds skill. `77` measures it directly on the same folds: 20 xgboost mean models,
all candidate drivers (tier T3) minus one covariate group at a time, and B's covariates (T0) plus one group at a time,
scored by the paired % change in RMSE of the log ratio (z = change in MSE / its se over casts), overall, by Ocean and
by Region. `ablate.R` is `trees.R` unchanged plus `src/t_ablate.R`.
