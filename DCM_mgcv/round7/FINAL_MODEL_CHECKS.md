# Required checks before the final model is reported (noted 4 Dec 2026)

These apply to the final brms version of the chosen formula. They are required, not optional.

## 1. Prior sensitivity
- Fit the final model with: (a) brms default priors; (b) weakly informative custom priors
  (e.g. normal(0, 1.5) on the ordinal cutpoints and fixed effects, exponential(1) or half-t(3, 0, 1)
  on the random-effect SDs and smoothness SDs); (c) a wider and (d) a narrower version of (b).
- Compare across fits: the probability curves by Region and depth, DCM depth, the date and cast
  SDs, and the held-out scores. Report the largest change.
- Run `priorsense::powerscale_sensitivity()` on fit (b): it flags parameters where the prior,
  not the data, drives the posterior, without refitting.

## 2. Bayesian model comparison
- Target: expected log predictive density for a NEW cast (elpd), date and cast effects integrated out.
- Do NOT use row-level PSIS-LOO (`loo()` on 1 m rows): rows within a cast are not independent, so
  leaving out one metre says nothing about predicting a new cast, and it favours over-flexible models.
- Use leave-cast-out instead: the held-out casts (validation + reserve, as in mgcv rounds 2-7) or
  `kfold(..., group = "cast")` with 10 folds for the top 3-5 formulas.
- Report elpd_diff +/- SE paired by cast, with SE clustered by date. Treat |diff| < 2 SE as a tie and
  prefer the simpler model.

## 3. Also
- Convergence: Rhat < 1.01, bulk and tail ESS > 400, no divergences.
- Posterior predictive checks: share of casts in each enhancement bin by Region and depth (observed vs
  replicated), and P(> 1.5x) at 10-20 m.
- Unseen dates: score on date_blocked_validation (13 dates, 117 casts).
