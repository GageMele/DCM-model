# Results, 22 November – 2 December 2026

Campaigns: **large75**, **family20**, **slope75**, **combo20**, **tlarge** and **cast20**. Their installers, case tables and model code are in [DCM_Ibex_scaleup_nov22_dec02](../../DCM_Ibex_scaleup_nov22_dec02/README.md). The step-by-step record is the [run log](../../operations/RUN_LOG_20261115_20261202.md).

All numbers are on the same held-out casts: primary validation (108 casts on dates seen in training) and date-blocked validation (117 casts on unseen dates). "elpd" is the conditional joint per-date held-out log predictive density on the chl_norm scale (higher is better). Unseen dates are handled by drawing new date effects. Log-scale families include the −log(ratio) Jacobian, so their elpd is comparable with the Gaussian fits. "cov90" is the share of observed rows inside the 90% interval, with a target of 0.90. "onset" is the onset-depth error in m. "div" is the number of divergent transitions.

## 1. Likelihood family (family20, 20% training)

All three fits use the lognormal half-shift terms (next150 case 1/2), with a different likelihood each.

| Family | Seen elpd / RMSE / cov90 | Unseen elpd / RMSE / cov90 |
|---|---|---|
| Lognormal (reference, next150 1/2) | −11,554 / 1.377 / 0.863 | −14,573 / 1.845 / 0.822 |
| **Student-t on log(ratio)** | **−9,853** / **1.333** / 0.859 | −14,212 / **1.827** / 0.817 |
| Gamma (log link) on ratio | −10,444 / 1.385 / 0.865 | **−14,045** / 1.895 / 0.816 |
| Skew-normal on log(ratio) | −11,928 / 1.362 / 0.861 | −14,475 / 1.910 / 0.818 |

Student-t on log(ratio) is the best family, and skew-normal gives no gain. Poisson was not tested, because the response is a continuous ratio.

## 2. Structure calibration (large75 cases 1–10, 20% training, lognormal)

| Change to lognormal half-shift | Seen elpd / RMSE | Unseen elpd / RMSE / onset |
|---|---|---|
| Date effect with a depth slope, `(1 + depth_hm \| Ocean:Region:date)` | −8,993 / 1.348 (13 div) | −9,547 / 1.814 / 14.0 |
| Date effect as a whole depth curve (3 natural-spline terms) | −10,990 / 1.602 | **broken**: new-date draws explode after exp() (RMSE 1,843) |
| Sigma tied to depth below the MLD | −10,578 / 1.394 | −13,753 / 1.846 / 10.8 |
| **Date slope + sigma by depth below MLD** | **−7,978** / 1.354 (18 div) | **−8,323** / 1.808 / 17.2 (19 div) |
| Peak profile, tighter priors | −9,007 / 1.422 | did not converge (R-hat 1.73) |

The date slope was the largest single gain since the lognormal likelihood. It costs onset accuracy on unseen dates.

## 3. Best combination (combo20, 20% training, adapt_delta 0.99)

| Model | Seen elpd / RMSE / cov90 / onset | Unseen elpd / RMSE / cov90 / onset |
|---|---|---|
| **Student-t + date slope + sigma by depth below MLD** | **−5,369 / 1.318** / 0.852 / 9.7 (1 div, 35 h) | **−6,249** / 1.809 / 0.825 / 18.2 (0 div) |
| Gamma + date slope + sigma by depth below MLD | −6,764 / 1.373 / 0.859 / 10.5 | −7,802 / 1.834 / 0.828 / 16.1 |

This is the best brms model so far: +6,200 seen and +8,300 unseen over the 15 November default. The family and structure gains add up, and Student-t removes the divergences.

## 4. More training data makes every model score worse

| Model | 20% | 40% | 75% |
|---|---|---|---|
| Student-t + slope + sigma | −5,369 / 1.318 | −6,110 / 1.345 (R-hat 1.010, 25 h) | still fitting on 2 Dec |
| Lognormal + slope + sigma | −7,978 / 1.354 | – | −8,397 / 1.365 (140 h) |
| Lognormal half-shift | −11,554 / 1.377 | – | −12,150 / 1.421 |
| Lognormal peak profile | −9,001 / 1.419 | – | −8,903 / 1.439 |
| Gaussian half-shift k7 (shape150 rescored) | −17,134 / 1.489 | – | −17,622 / 1.453 |

Each cell is seen-date validation elpd / RMSE, scored on the same 108 validation casts in every column. The pattern holds for every model, and the 90% coverage stays at about 0.85.

**Diagnosis.** Every model treats the ~140 1 m rows of a cast as independent observations given the date effects. Rows within a profile are strongly correlated, so adding casts makes the posterior far more confident than the data justify, and any misfit in shape is then penalised harder on new casts. A 75% fit sees 114,136 rows, but only about 810 independent profiles.

**Test in flight (cast20).** The Student-t best model plus a random offset and depth slope for each cast, `(1 + depth_hm || cast_key)`, on 20% seen, 20% unseen and 40% seen. Its joint elpd integrates each new cast's effect by adaptive Gauss–Hermite quadrature. A Monte Carlo draw of one cast effect per posterior draw underestimated the joint density badly (−82 vs the exact −43 on a test fit). If the diagnosis is right, coverage should rise towards 0.90 and 40% should beat 20%.

## 5. Other 75% / 50% / 40% fits (large75)

| Case | Model | Seen elpd / RMSE / reserve RMSE |
|---|---|---|
| 18 | Gaussian regional tensor, 75% | −16,965 / **1.335** / 2.635 (177 h) |
| 19 | Lognormal GI + sigma by depth, 75% | −11,314 / 1.416 / 2.829 |
| 20, 21 | Gaussian regional MLD-varying k7 / rs15, 75% | −17,422 / 1.410; −17,374 / 1.401 |
| 22 | Gaussian GI + sigma by depth, 50% | −13,738 / 1.480 |
| 23 | Lognormal pooled MLD + sigma by depth, 40% | −10,722 / 1.394 |
| 24 | Gaussian pooled MLD + sigma by depth, 40% | −13,274 / 1.417 |
| 26 | Lognormal + sigma by depth, 75% | −11,264 / 1.416 |
| 27 | Lognormal distance-by-depth + sigma by depth, 75% | −11,306 / 1.415 |
| 29 | Lognormal 1 m bin means, 75% | −11,004 / 1.415 / 2.633 |
| 30, 31 | Gaussian sigma by depth / + distance by depth, 75% | −13,788; −13,824 |
| 11–17 | shape150 75% Gaussian fits, rescored with elpd | −17,534 to −17,753 |

Sigma by depth rescues most of the Gaussian deficit, but no Gaussian model comes close to the log-scale families. The tensor gives the lowest Gaussian RMSE at a cost of 7 days per fit.

## 6. Operations

- Ibex `batch` has a hard 14-day limit per job (`MaxTime=14-00:00:00`).
- **Run times:** Student-t is about 2× slower than lognormal, and a 75% brms fit takes 5–10 days.
- **Ibex outages, 18–21 Nov and again around 28 and 30 Nov:** the patched controllers retried their Slurm queries, and no fit was lost.
- **shape150, closed 22 Nov:** all 73 unfinished fits were 7-day timeouts, not code errors. 7 finished 75% fits were checked, and the 13 never-submitted fits were deferred.

## What this changed

On 2 December Gage decided to restart from basics. See [RESTART_FROM_BASICS.md](../../docs/RESTART_FROM_BASICS.md). The brms results above become the reference that the simpler models must match or beat.
