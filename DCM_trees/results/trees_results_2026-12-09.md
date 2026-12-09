# Boosted-tree benchmark and covariate drop-one / add-one test (9 Dec 2026)

Runs: trees/run_20261209T120353Z (73_trees.sh), trees/ablate_20261209T121342Z (77_trees_ablation.sh). Folds = round 17
(date folds seed 1001; cruise folds seed 2001: whole Pacific cruise visits held out; Red Sea = dates, one cruise per Region).
Metric: RMSE of log(chl / surface chl) on held-out rows, paired % change; z = change in MSE / se over casts.

## 1. B's form vs trees with B's covariates (T0)
| | all | Pacific | Red Sea |
|---|---|---|---|
| date folds, T0 vs B | -10.0% | -17.2% (mostly 80-150 m) | +5.3% |
| cruise folds, T0 vs B | +3.9% | +1.4% | +18.2% |
Within known cruises, trees find extra deep Pacific structure in B's covariates; for a new cruise B's additive form transfers
better. B's form is not the weak point for new cruises.

## 2. Tiers (cumulative)
| | T1 physics | T2 + time/place/ENSO | T3 + surface chl | T4 + DO |
|---|---|---|---|---|
| date folds vs B | -22.7% | -33.1% | -43.7% | -44.6% |
| cruise folds vs B | +6.8% | +3.1% | -14.8% | -8.2% |
Only surface chl (T3) beats B for a new cruise. DO adds nothing (worse in cruise folds; Pacific only, co-response).

## 3. Add-one to B's covariates (% change in RMSE; < 0 = helps), date / cruise folds
| group | date folds | cruise folds | read |
|---|---|---|---|
| surface chl | -23.2% (z -11) | -25.7% (z -20) | real and transferable, but it is the denominator (see 5) |
| temperature (surface T, T) | -15.1% (z -8) | -2.0% (z -3) | small transferable part |
| season / year | -17.1% (z -11) | -1.0% (z -0.8) | cruise label; drop-one from FULL in cruise folds IMPROVES 11% |
| ENSO phase | -15.1% (z -14) | -0.4% (z -1.0) | cruise label (La Nina 106 dates, El Nino 5) |
| salinity / N2 (Pacific only) | -10.0% (z -7) | +2.7% (z +3) | cruise label, hurts new cruises |
| MLD | -3.2% (z -3) | -0.2% (z -0.5) | adds nothing once dT is in (agrees with round 15) |
| stratification | -2.1% (z -1.3) | +0.7% (z +1.4) | nothing alone |
| location (lat, lon) | +4.9% | +4.6% | hurts |
Drop-one from FULL: distance +2.7% (z 3.9) / +1.1% (z 4.0) -> small, consistent: keep. dT drop-one is not informative
(dT = surface T - T, both in FULL).

## 4. High Pacific cruises held out (median cast peak, cruise folds): obs / B / T3
Mariana HA1101 4.75 / 1.11 / 1.72; NWHI HA1305 4.49 / 1.17 / 2.28; Samoa HA1201 6.43 / 2.22 / 2.94; Hawaiian HA1304 3.67 /
1.40 / 2.66. Surface chl recovers part of the gap; Mariana HI0901 (low, Chl vs Upoly sensor question) gets worse (1.27 / 3.61 / 2.80).

## 5. Caveat on surface chl
The covariate is the response's own denominator: surface_chl = median Chl at 5-15 m (DCM_Ibex_workflow/01_prepare_data.R,
lines 131-137). log ratio = log Chl(z) - log S, so part of the gain is mechanical (shared sampling noise; subsurface chl
varying less than S). A defensible test needs an independent surface value, e.g. satellite chl at the cast position and date.

## 6. Interval coverage for a new cruise (cov90, rows): B 0.67, T3 0.77; all models under-cover new cruises (as round 17).

Decision (Gage, 9 Dec): keep B's covariates; surface chl is reported in the discussion, not added to B.
