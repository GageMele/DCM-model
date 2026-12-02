# Timed-out models and the large-fraction run (plan, 22 Nov 2026)

Source: `shape150_wrapup_20261122T080144Z.tar.gz` (shape_results.csv, case status, sacct), plus the next150, round3 and bins1m results. Nothing has been submitted.

## 1. Are any of the timed-out models promising?

There are 73 shape150 fits that hit the 7-day limit. Their finished twins at smaller fractions say what they would likely show.

| Group | Timed out | Evidence from finished twins | Rerun? |
|---|---:|---|---|
| Non-tensor 50% fits: mostly k = 9–15 or k = 15 only in Central/South RS, plus k7 no-MLD (55), interaction (58) and all six regional-MLD fits (70–72, 122, 123, 135) | 20 | k makes almost no difference at any fraction. At 50%: half-shift k7 1.556 vs k11 1.546; full shift k7/k9/k13 1.554/1.557/1.565; no-MLD k9/k11/k15 1.592/1.596/1.593. The no-MLD and interaction structures finished at other k values. Regional MLD has no 50% result: at 40% it scored 1.444–1.456, vs 1.400–1.409 at 20%. | No; regional MLD is in the scale-up list |
| Regional tensors t2(depth, MLD, by = Region), at 20/40/50% | 28 | At 20% they took 60–160 h and were mostly worse than regional MLD (val RMSE 1.51–1.63 vs 1.40), with R-hat up to 1.18. The exceptions are **case 252** (tensor half-shift, half-normal scale priors: val RMSE **1.321**, the best seen-date RMSE of any 20% fit, cov90 0.891, R-hat 1.006) and case 160 (tensor at 40%, 1.406, the best at 40%). On unseen dates the one converged tensor (280) was worse than the half-shift (2.10 vs 1.96). | Only 252's structure, at 75% |
| 75% fits (15) and 100% fits (9) | 24 | No results. From 10% to 50%, held-out RMSE did not improve. Half-shift k7 scored 1.400, 1.489, 1.521 and 1.556 at 10, 20, 40 and 50%, with reserve RMSE flat (2.98 → 2.65 → 2.67 → 2.68). Four different 20% cast selections of the same model range from 1.49 to 1.78, so the choice of casts matters more than the amount of data. The 7 finished 75% fits will answer this directly once they are checked. | Covered by the scale-up below |
| Width warp +0.5 at 50% (230) | 1 | No warp improved both cohorts at 20% or 50% | No |

So no timed-out fit is worth rerunning unchanged on raw rows. The one structure with a real case is 252's tensor half-shift, which goes into the scale-up list.

## 2. What runs next: large75 (raw rows only)

Gage's call on 22 Nov: no 5 m bins, because the final model runs on the full raw data. New formulas are tested on 10–30% of the data. The top models run on a large fraction of the casts, scored on seen dates only (no date-blocked large split).

Installer: [12_create_large75.sh](12_create_large75.sh). It creates `experiments/large75_<stamp>` with the 31 cases in [large75/case_sources.tsv](large75/case_sources.tsv). Nothing is submitted until Gage runs it.

### Cases

| Cases | What | Data | CPUs / draws |
|---|---|---|---|
| 1–10 | New formulas on the lognormal half-shift, both splits: date effect with a depth slope; date effect as a depth curve (natural spline, 3 df); sigma tied to depth below the MLD; slope + that sigma; peak profile with tighter peak-depth and width priors and adapt_delta 0.99 | 20% (primary p20 and date-blocked p20) | 16; 1000 + 2000 |
| 11–17 | The 7 finished shape150 75% Gaussian fits (no-MLD k7, half k7/k11, full shift k7/k11, shared MLD k7, half rs15), rescored with elpd; no refit | 75% | check only |
| 18–21 | Tensor half-shift (252 settings), LN GI + sigma by depth, Gaussian regional MLD k7 and rs15 | 75% | 40; 1000 + 1000 |
| 22 | Gaussian GI + sigma by depth | 50% | 40; 1000 + 1000 |
| 23–24 | Pooled regional MLD + sigma by depth, LN and Gaussian | 40% | 40; 1000 + 1000 |
| 25–31 | LN half-shift, LN sigma by depth, LN distance by depth, LN peak, LN 1 m histogram, Gaussian sigma by depth, Gaussian distance by depth | 75% | 32; 1000 + 2000 |

The reference for cases 1–10 is next150 1/2 and 13/14 (same splits, same raw rows, same scoring).

### Why the slow models get fewer draws, more CPUs, and smaller fractions

Fit-time multipliers from shape150 (same model, same k): 50% at 16 CPUs took 3.2–7.6× the 20% time; 75% at 32 CPUs took 3.8–6.9×. The 20% times of the slow models are 58 h (LN GI), 60 h (tensor 252), 93 h (G GI), 124 h (LN pooled MLD) and 143 h (G pooled MLD). With 1000 + 2000 draws at 32 CPUs, several would land near or over the 14-day limit. So they get a whole 40-core node and 1000 post-warmup draws per chain (4,000 draws, still twice what scoring uses). Estimated times are then about 180–190 h for the 75% fits, about 165 h for G GI at 50%, and about 165–250 h for the pooled-MLD models at 40%. At 50% the pooled-MLD fits could need 290–440 h, which risks a timeout.

If no node that matches the fit constraint has 40 CPUs, the installer drops those cases to the largest size that fits (32 if `sinfo` can't be read).

### Run settings

- Fit time limit 14-00:00:00 (partition maximum; `FIT_TIME=...` overrides). Check time limit 3 days.
- Up to 40 jobs and 720 CPUs at once (shape150 ran 1,024 CPUs). Edit `dispatch_limits.json` in the experiment to lower it.
- Scheduler fixes for this campaign only: a failed `sacct`/`squeue` call is retried for about 30 min instead of killing the controller, and check jobs for 40–75% fits get 128 GB.
- Run order: rescoring first, then the 10 calibration fits, then the slow fits, then the faster 75% fits. With the 720-CPU cap all of them start at once if Ibex has room.

## Limits to keep in mind

- No date-blocked split at 75%, so the large fits test seen dates only. The calibration fits at 20% are the unseen-date test.
- The obsolete bins plan (`12_create_scale75.sh`, `scale75/`) was never run and has been removed.
