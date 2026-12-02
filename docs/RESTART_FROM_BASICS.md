# Restarting from basics (2 December 2026)

## Why

By the end of November the project had about 900 brms fits across a dozen campaigns. The best model had become complicated: Student-t on log(ratio), regional curves in depth − ½·MLD, distance, a date offset and depth slope, ENSO, and sigma by depth below the MLD. Each 20% fit took about 35 h, and each 75% fit 5–10 days. Two findings showed that complexity had run ahead of understanding:

1. **More data made every model worse** on the same held-out casts (see [results/20261202](../results/20261202/README.md), section 4). That points to a basic misspecification: the rows within a cast are treated as independent, so the model is overconfident. A per-cast random effect was never part of any model.
2. **No simple reference existed.** Every model was compared with another complicated model, so nobody knew how much each ingredient (Region, MLD, dates, family, …) actually buys.

On 2 December Gage asked to "essentially start this project again from near scratch", in these steps:

- Fit a base model where chl_norm varies with depth only.
- Add one variable at a time.
- Decide which grouping variables are random effects: sampling date, cast, ENSO, and possibly Region or Ocean.
- Decide which variables are fixed effects, so their influence can be seen: distance (log10 and raw), MLD, temperature, and the temperature drop below the surface.
- Test whether Bayesian brms is needed at all, or whether a GAMM in mgcv does the job.

## Goal (unchanged)

Predict the vertical distribution of normalised chlorophyll, `chl_norm = (Chl − surface Chl) / surface Chl`, from 10 to 150 m, across the 8 Red Sea and Pacific regions. The aim is a model that reproduces where enhancement starts, how fast it rises, and the depth and size of the maximum. The random effects should absorb the non-random sampling (cruises, dates, casts). The fixed effects should show the influence of the physical drivers.

## Design: the model ladder

Package: [DCM_basics](../DCM_basics/README.md). One Slurm job runs about 29 mgcv GAMMs in sequence. Each step adds one thing to the previous step.

| Step | Models | Question |
|---|---|---|
| A | depth only: Gaussian on chl_norm, lognormal, **Student-t on log(chl_norm + 1)** | What does a profile with no other information look like, and which family? |
| B | + Ocean curves; + Region curves (fixed); Region as random smooths; Ocean fixed + Region random | How much is geography, and should Region be fixed or random? |
| C | + date offset; + cast offset; + cast depth slope; + date slope; + ENSO | How much do the sampling-structure random effects matter, and does a cast effect fix the overconfidence? |
| D | one covariate at a time on top of C: log10 distance; raw distance; MLD; depth measured from ½·MLD; **temperature**; **temperature drop below the 5–15 m value** | Which physical variables carry information about the profile? |
| E | C + the D terms that improved validation | A first "full" simple model |
| P | B2, C6, the brms-best analogue, + cast effects, E1, all on the 20% training set | Same models and data as the brms fits: is the Bayesian machinery worth it? |
| U | the same on the date-blocked 20% split | Does it hold on unseen dates? |

Covariates enter as a main smooth plus a depth interaction (`s(x) + ti(depth, x)`). That way a variable can shift the profile, and it can also change the profile's shape. Temperature is not in the frozen model data. The script joins it back from the raw CTD file by `cast_key` and depth, rebuilding `cast_key` exactly as `01_prepare_data.R` does, and reports the match rate.

**Training data.** The main ladder uses the frozen 75% set (810 casts, 114k rows), because mgcv is fast enough. P and U use the 20% sets, for direct comparison with brms.

**Scoring.** Every model is scored on the same held-out casts (primary validation; reserve as the independent check), on the chl_norm scale:

- **elpd_cast** is the sum over held-out casts of log p(whole profile). A new cast's random offset and slope, and a new date's on unseen dates, are integrated out exactly by adaptive Gauss–Hermite quadrature, so correlated rows are not counted as independent evidence. For a model without such effects, it is the plain sum of row log densities. On seen dates it equals the joint per-date elpd used for the brms fits.
- **rmse** and **mae** use the median prediction.
- **cov90** is the 90% predictive coverage, with a target of 0.90.
- **dcm_mae** is the error in the depth of the profile maximum.
- Fit time, effective degrees of freedom, AIC and the estimated random-effect SDs are also recorded.

Predictions use the plug-in fitted parameters. Validation is used to pick the D terms for E1, so the reserve casts are the honest check of E1.

## Bayesian or not?

mgcv's GAMMs are empirical Bayes: penalised regression splines and Gaussian random effects with smoothing parameters and variance components estimated by REML. They take minutes. brms adds full posterior uncertainty for every variance component. It also adds distributional sub-models (sigma by depth, which mgcv's Student-t family cannot do) and nonlinear models such as the peak profile, at a cost of days.

The P block answers the question empirically: same training casts, same held-out casts, same metrics as brms combo20 (−5,369 / RMSE 1.318 / cov90 0.852) and cast20. If mgcv comes close, it becomes the model-building tool. brms is then needed only where its extras pay off, if anywhere.

## What carries over from the brms work

- Log-scale families beat Gaussian by a wide margin. Student-t on log(ratio) was the best.
- Regional curves matter. Region-specific MLD terms help seen dates and hurt unseen dates.
- A date effect that varies with depth (date slope) was the largest structural gain. Sigma tied to depth below the MLD helped too.
- The half-MLD depth coordinate beat no-MLD in every date-blocked comparison.
- 5 m bins are about 35× faster at equal accuracy, but Gage wants the final model on raw 1 m rows.

## Next decisions after the ladder

1. Which random-effect structure (step C) and whether Region is fixed or random (step B).
2. Which covariates stay (step D/E), judged on both validation and reserve, and on unseen dates (U).
3. Whether mgcv is enough (P), or which brms feature is worth its cost.
4. Then build the final model upwards from that base, at 75–100% of the casts, and keep a fresh untouched grouped test set for the final claim.
