# Scale-up and refinement campaigns, 22 November – 2 December 2026

All of these are brms campaigns run on Ibex with the shape150 scheduler (one controller job per campaign; fits named `dcm-s150-<token>-fit_NNN`). Each installer creates a new experiment under `experiments/`, embeds its case table (md5-checked), patches only its own copy of the code, runs preflight (builds every Stan model), and submits the controller. **Running an installer submits real jobs.** Results: [results/20261202](../results/20261202/README.md). Run record: [run log](../operations/RUN_LOG_20261115_20261202.md).

| Script | Campaign | What it does |
|---|---|---|
| `10_shape150_wrapup.sh` | shape150 | Read-only wrap-up: per-case status and failure reasons (all 73 unfinished fits were 7-day timeouts) |
| `11_shape150_check_finished.sh` | shape150 | Defers the 13 never-submitted fits; checks the 7 finished 75% fits |
| `12_create_large75.sh` | large75 (31 cases) | 20% calibration of new structure (date slope, date curve, sigma by depth below MLD, peak with tight priors), rescoring of shape150 75% fits, and 40/50/75% fits of the best setups. Plan: `scale_up_plan_2026-11-22.md` |
| `13_status_large75.sh` | all of the below | Read-only status of large75, family20, slope75, combo20, tlarge and cast20 |
| `14_create_family20.sh` | family20 (6) | Student-t, gamma and skew-normal likelihoods; patches scoring to the chl_norm scale with the log-scale Jacobian |
| `15_create_slope75.sh` | slope75 (1) | Lognormal + date slope + sigma by depth below MLD at 75% |
| `16_create_combo20.sh` | combo20 (4) | Student-t and gamma with date slope + sigma by depth below MLD, 20% seen and unseen |
| `17_create_tlarge.sh` | tlarge (2) | The Student-t best model at 40% and 75% |
| `18_create_cast20.sh` | cast20 (3) | The Student-t best model + per-cast offset and depth slope; scoring integrates new-cast effects by adaptive Gauss–Hermite quadrature (`cast20/models_cast_addon.R`) |

Sub-folders hold each campaign's `cases.tsv` and, where the campaign introduced new model code, its `models.R`. family20's `models.R` is the one combo20, tlarge and cast20 copied. Scoring code is the bins1m `scoring.R` (see [DCM_Ibex_bins1m](../DCM_Ibex_bins1m/)) plus the patches embedded in `14_create_family20.sh` and `18_create_cast20.sh`.

Experiments on Ibex:

| Campaign | Experiment | Token |
|---|---|---|
| large75 | `large75_20261122T101524Z_1665900` | 292f361a16 |
| family20 | `family20_20261125T082627Z_2429374` | ef6aa4521d |
| slope75 | `slope75_20261125T142338Z_1903729` | 5e5f93c482 |
| combo20 | `combo20_20261128T091211Z_3255475` | ef7ea96d9a |
| tlarge | `tlarge_20261130T080458Z_2390336` | 018c077dd1 |
| cast20 | `cast20_20261202T080200Z_2488927` | 6790a225ce |
