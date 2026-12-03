# DCM enhancement model: project status report

3 December 2026

## Summary

We have a final model. **F1** is an ordinal model of the enhancement bins (1.5×, 2×, 3×, 4×, 5×, 6× the surface value). It is fitted with mgcv on all 1,080 casts and 156 dates, and its four ingredients are listed below. It fits in about 3 minutes; the brms models took days.

- **Region depth curves:** one depth curve per region, in plain depth. There is no MLD term.
- **Temperature:** the temperature drop below the surface (dT).
- **Date effects:** a random offset for each date.
- **Cast effects:** a random offset for each cast.

Both random offsets are anchored at the 10 m reference depth, so they are zero at the surface and grow to full size by 30 m.

On held-out casts (the 75% fit of the same model, Q1) it has the best or tied-best probability scores of everything tried: Brier score for P(> 1.5×) of 0.108 (validation) and 0.116 (reserve). It gets the surface right (P(> 1.5×) at 10–20 m: 0.014 predicted vs 0.012 observed), where the original notebook model said about 0.30. On dates it never saw, its Brier score is 0.122.

Its main remaining flaw is too much > 6× at 120–150 m in Hawaii and Mariana (about 10–15% predicted vs 1–3% observed). The fitted model is saved on Ibex at `round5/run_20261203T095216Z/results/F1_final_model.rds`.

## Where we started

The starting point was the brms model in `archive/notebooks/original_final_50.Rmd`:

```
chl_norm ~ 1 + Region + log10_distance + s(depth, by = Region, k = 15)
         + (1 | Ocean:Region:date) + (1 | Ocean:Region:enso),  family = gaussian()
```

Its probability plots come from `posterior_predict(re_formula = NA)`. They showed a 30–50% chance of > 1.5× enhancement at 10 m and at 250 m, where there is almost none. Two causes:

- **One spread at every depth.** A single Gaussian sigma, sized by the large swings around the DCM, is also applied at the surface, where chl\_norm is close to 0 by definition.
- **Rows treated as independent.** Each cast contributes about 140 rows at 1 m spacing, modelled as independent given the date. Adding data made the model more confident, not more accurate: every brms model scored worse on held-out data at 75% of the training data than at 20%, and its 90% intervals covered only about 85% of observations.

From October to late November we ran several hundred brms fits on Ibex (shape150, next150, round3, bins1m, large75, family20, combo20, tlarge, cast20), each taking 1–7 days. On 2 December we restarted from basics in mgcv, adding one ingredient at a time and scoring every step on held-out casts.

## Data and scoring

Every comparison uses the same frozen split files, all at 1 m resolution, 10–150 m, across 8 regions (North, Central and South Red Sea; Samoa, Mariana, Equatorial, NWHI, Hawaii).

| Set | File | Casts | Dates | Rows |
| --- | --- | --- | --- | --- |
| Training (75%) | primary\_p75\_frozen | 810 | 149 | 114,136 |
| Validation (held-out casts) | primary\_validation | 108 | 78 | 15,226 |
| Reserve (held-out casts) | primary\_reserve | 108 | 82 | 14,986 |
| Unseen dates: training | date\_blocked\_p20\_repeat\_20261022 | 216 | 111 | 30,456 |
| Unseen dates: test | date\_blocked\_validation | 117 | 13 | 16,497 |
| All casts (final fit) | primary\_p100\_all | 1,080 | 156 | 151,962 |

The response is chl\_norm = (Chl − surface Chl) / surface Chl, with the surface value taken at 5–15 m. Temperature comes from the raw CTD file and matched 100% of rows.

Scores, all computed on held-out casts with the new cast's and date's random effects integrated out:

- **Brier (brier15):** squared error of P(> 1.5×). Lower is better. The main score for the probability plots.
- **Log score:** log probability of the observed bin. Higher is better.
- **Calibration (calib15):** mean gap between predicted and observed P(> 1.5×) over Region × 10 m bands.
- **Surface and deep checks:** predicted vs observed P(> 1.5×) at 10–20 m and 140–150 m.
- **elpd\_cast:** log density of each whole held-out cast (continuous models only).

Differences between two models are paired by cast and given a standard error from per-date sums, because casts on the same date share effects. A difference under about 2 SE is not a clear difference.

One caveat: the date-blocked reserve file is the same as the primary reserve, so 65 of its dates appear in the date-blocked training set. Only its validation file is a true unseen-dates test.

## Models tried

Ten brms campaigns (October to November) and six mgcv rounds (2–3 December). Newest first.

| Date | Campaign | What it tested | Result |
| --- | --- | --- | --- |
| 3 Dec | mgcv round 5 | Final model on all casts; one binomial model per threshold (K1) | K1 Brier −74 ± 46 (not clear) but log score −4,000 ± 2,400 and jagged bins. **F1 = final model.** |
| 3 Dec | mgcv round 4 | Ordinal, no MLD; with/without dT, slopes, unanchored, 50 m anchor, variance by region; unseen dates | **Q1 wins** (Brier 0.108 / 0.116). Dropping MLD/2 fixed South RS. Variance by region, slopes, 50 m anchor: no gain. |
| 2–3 Dec | mgcv round 3 | Anchoring fixes; MLD forms (none, ¼ to 1× MLD, log MLD, log(depth/MLD), dT axis, in-situ temperature) | No MLD gives the best probability scores. MLD fraction, log vs raw MLD: no difference. Ordinal + anchored offset (O1) gets the surface right. |
| 2 Dec | mgcv round 2 | dT, MLD/2 curves, effects anchored at 10 m, spread by depth, ordinal | Anchoring +1,089 ± 412 / +1,628 ± 408 elpd and surface 0.27 → 0.09. Ordinal best Brier. |
| 2 Dec | Surface tests | Why the original plot shows enhancement at 10 m | Cause: one spread at every depth and random offsets that shift the whole profile. Ordinal model best on every probability score. |
| 2 Dec | mgcv basics ladder (29 models) | Depth only → regions → random effects → covariates; mgcv vs brms | Student-t best family; cast offset + slope the largest gain (−9,587 → −3,487); dT best covariate; ENSO and distance nothing. mgcv beat brms (−3,699 vs −5,369 at 20%). |
| 2 Dec | brms cast20 | Per-cast random effects in brms | Still running at the time of writing. |
| 30 Nov | brms tlarge | Student-t + date slope + sigma by MLD at 40% and 75% | 40% worse than 20% (−6,110 vs −5,369); 75% still running. |
| 28 Nov | brms combo20 | Student-t and Gamma with date slope + sigma by MLD | Best brms model: Student-t, −5,369 seen / −6,249 unseen. |
| 25 Nov | brms family20, slope75 | Student-t, Gamma, skew-normal; lognormal slope at 75% | Student-t +1.7k elpd over lognormal. 75% worse than 20%. |
| 22 Nov | brms large75 | 31 fits: calibration variants, 40–75% data | Date slope the largest brms gain (+2.6k seen, +5.0k unseen). More data never helped. |
| 9 Nov | brms round3, bins1m | Gaussian refits; 1 m histogram bins | Regional MLD helps seen dates only. |
| 28 Oct | brms next150 | Lognormal, sigma by depth, pooled shape, distance, Gaussian peak | Lognormal half-shift best on unseen dates at the time. |
| Oct | brms shape150 (\~280 fits) | Depth curve shapes, MLD forms, tensors, k, data fraction | MLD by region best on seen dates (val RMSE 1.40). Tensors slow (72–81 h) and worse; 73 fits hit the 7-day limit. |

## What performs best

The ordinal model Q1 (75% fit of F1) is best or tied-best on every probability score. The scores below are on held-out casts, from rounds 4 and 5. The observed P(> 1.5×) at 10–20 m is 0.012.

| Model | Brier, validation | Brier, reserve | Log score, validation | Calibration | P(> 1.5×) at 10–20 m |
| --- | --- | --- | --- | --- | --- |
| **Q1: ordinal, depth curves + dT + anchored offsets (final)** | **0.108** | **0.116** | **−0.839** | **0.083** | 0.014 |
| Q6: Q1 with variance by region | 0.108 | 0.117 | −0.853 | 0.084 | 0.013 |
| Q5: Q1 with anchor ramp to 50 m | 0.109 | 0.116 | −0.847 | 0.088 | 0.012 |
| O1: Q1 with curves in depth − MLD/2 | 0.109 | 0.122 | −0.859 | 0.095 | 0.011 |
| Q2: Q1 without dT | 0.110 | 0.122 | −0.849 | 0.076 | 0.016 |
| Q3: Q1 + anchored slope | 0.109 | 0.122 | −0.872 | 0.093 | 0.043 |
| K1: one binomial model per threshold | 0.103 | 0.115 | −1.102 | 0.076 | 0.013 |
| T0: Student-t, same terms + slope | 0.115 | 0.125 | −0.869 | 0.105 | 0.069 |
| R3ref: Student-t, curves in depth − MLD/2 + dT (round 3) | 0.136 | 0.140 | −0.967 | 0.168 | 0.091 |

For comparison, an analogue of the original notebook model (surface test S0) predicted 0.325 at 10–20 m.

The Q1, Q5 and Q6 rows are within noise of each other, and Q1 is the simplest. K1 has a slightly lower Brier score, but the difference is not clear (−74 ± 46). Its log score is much worse and its bins are jagged.

On unseen dates (13 dates, 117 casts), Q1 scores Brier 0.122. The MLD/2 versions score 0.131 (ordinal) and 0.137 (Student-t). Calibration on new dates is about twice as loose as on seen dates (0.16 vs 0.08).

The final plots are `F1_pacific.png` and `F1_redsea.png` in `round5/run_20261203T095216Z/results/plots`.

## What parameters matter

The structure of the model matters far more than any covariate. Ranked by size of effect:

| Ingredient | Effect (held-out casts) | In the final model? |
| --- | --- | --- |
| Per-cast random effects | Largest gain of all: elpd −9,587 → −3,487 with a cast offset + depth slope (basics ladder) | Yes (offset) |
| Region-specific depth curves | elpd −19,536 (one shared curve) → −13,506 | Yes |
| Anchoring random effects at 10 m | elpd +1,089 ± 412 / +1,628 ± 408; surface P(> 1.5×) 0.27 → 0.09 | Yes |
| Ordinal likelihood (vs Student-t) | Brier 0.108 vs 0.115 (+132 ± 44 on reserve); surface 0.014 vs 0.069 | Yes |
| Likelihood for continuous models | Student-t on log ratio ≫ lognormal ≫ Gaussian (elpd −21,761 / −23,445 / −34,065, depth only) | n/a |
| Per-date random effects | elpd −13,506 → −12,000 | Yes (offset) |
| Temperature drop below the surface (dT) | Best covariate: elpd +275 over the random-effects model; Brier +82 ± 55 worse without it (reserve) | Yes |
| Random depth slope (with an ordinal model) | Worse log score (−509 ± 174); surface 0.014 → 0.043 | No |
| Random-effect variance by region | No gain (Brier +4 ± 11) | No |
| MLD in any form (depth − f·MLD for f = ¼ to 1, log MLD, raw MLD, log(depth/MLD)) | Small elpd gain for Student-t on one holdout set; worse probability scores (Brier 0.124–0.136 vs 0.115); breaks South RS | No |
| In-situ temperature (instead of dT) | No better than dT | No |
| ENSO phase | Nothing | No |
| Distance from land | Slightly negative (elpd −89 to −110) | No |

The exact form of MLD does not matter. Fractions from ¼ to 1 are within noise of each other, and log MLD scores the same as raw MLD (B4 vs B4m) because a smooth adapts to either scale. Dropping MLD entirely gives the best probability scores.

## What we learned

1. **Model the cast, not just the rows.** About 140 rows from one cast are not 140 independent observations. Without per-cast effects, more data made every brms model more confident and less accurate. With cast effects, 75% of the data beats 20% (elpd −3,395 vs −3,704).
2. **Respect the surface reference.** chl\_norm is zero at 5–15 m by definition. Random effects that shift the whole profile create false enhancement at the surface. Anchoring them to zero at 10 m fixed it.
3. **Model the question being asked.** The plots ask for the probability of each enhancement bin. An ordinal model of the bins answers that directly, and beats every continuous model on the probability scores.
4. **MLD is not needed.** Once temperature drop and the random effects are in, every form of MLD gives worse probability scores. Shifting depth by MLD/2 distorted the South Red Sea profile badly (> 6× peak 0.37 vs 0.9 observed).
5. **mgcv is enough, and fast.** The same structure fits in 2–3 minutes in mgcv versus 1–7 days in brms. On the same data, mgcv also scored better (elpd −3,699 vs −5,369 at 20%). Fast fits let us test about 80 variants in two days.
6. **Score on held-out casts with paired uncertainty.** A posterior predictive check on training data could not have caught the problems in points 1 and 2. Paired, date-clustered standard errors separated real gains from noise (many apparent gains were under 2 SE).
7. **Flexibility has a cost.** One model per threshold (K1) and random slopes both add flexibility, and both scored worse on held-out casts (log score −4,000 and −509).

## Limitations and next steps

Known limitations of F1:

- **Too much > 6× at depth in Hawaii and Mariana** (about 10–15% at 120–150 m vs 1–3% observed). The ordinal model has one fixed spacing between bins, so it cannot narrow the spread for one region at depth.
- **Looser on unseen dates.** Calibration error is about twice as large on new dates (0.16 vs 0.08), from only 13 test dates.
- **NWHI** is observed at about 0.3 at every depth; all models smooth this into a single peak.
- **No posterior intervals.** mgcv gives point estimates with approximate standard errors, not full posterior draws.

Recommended next steps, in order:

- [ ] Make the publication figures from F1: the filled probability plots by region, plus observed vs predicted for each threshold.
- [ ] Add uncertainty bands to the probability curves by simulating from F1's coefficient covariance (fast, no refit).
- [ ] Cancel the remaining brms jobs (cast20 and tlarge); they test structures F1 has superseded.
- [ ] Optional: refit F1's structure in brms on 20% of the data for full Bayesian intervals. With cast effects and an ordinal likelihood, the brms fit should no longer degrade with more data.
- [ ] Optional: try a scale term for the ordinal model that varies by region and depth, a direct fix for the deep > 6× over-prediction.
- [ ] Write the methods text: likelihood, terms, anchoring, holdout design and scores.

All scripts, plots and logs are in the GitHub repository: `DCM_mgcv/` (one folder per round), `results/20261203/` (final plots) and `operations/RUN_LOG_20261202_20261203.md`. This report is also saved there as `docs/STATUS_REPORT_20261203.md`.
