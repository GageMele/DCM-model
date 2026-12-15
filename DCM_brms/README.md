# brms rounds after the restart (4–6 December 2026)

Two brms packages followed the mgcv rounds. Each installer (`NN_*.sh`) embeds its R script, checks the md5, runs a data check (`DRY=1`) and submits one Slurm job per model. Status scripts are read-only.

## Round 1: ordinal model of the enhancement bins ([round1](round1/))

The mgcv F1 structure translated to brms: cumulative logit on the enhancement bins (1.5x ... 6x the surface value), Region depth curves, dT, anchored date and cast offsets, trained on every 5th metre of 75% of casts and scored on all 1 m rows of the held-out casts.

| Model | What it tested | Result |
|---|---|---|
| B1d / B1w / B1s | default / weak / strong priors | Strong priors bias the curves; the "weak" normal(0, 2.5) prior shrank the Region contrasts (fixed by sum-to-zero coding) |
| B1v / B1n | sum-coded Region, wide / narrow priors | Curves agree within 0.03: priors no longer matter |
| B2w | spread (disc) by Region and depth | Better cast-level elpd, same row scores |
| B3w | Student-t on log(chl_norm + 1) | Unconverged (100% treedepth hits), dropped |
| B4v | dT by Ocean | The one clear structural gain |
| B5w | shrunk regional dT (t2) | Very slow, unconverged |
| B6w / B7v | log distance x depth by Ocean | No skill gain; near reef (2 km) the enhancement starts shallower |
| B8v | B7v + ENSO by Ocean | Submitted 6 Dec |

B7v was proposed as the final model on 6 December (spec: `brms1g.R`, `47_brms_final.sh`, `51_brms_checks.sh`). Gage put it on hold the same morning: the bins cap the Red Sea, where enhancement reaches 30–90x, and he wants a continuous response on all 1 m rows with the full posterior.

## Round 2: continuous model on all 1 m rows ([round2](round2/))

`55_brms2.sh` (installer) and `56_brms2_status.sh`; the R source is in [round2/src](round2/src/) (`brms2.R` = `p_head.R` + `p_data.R` + `p_model.R` + `p_run.R`).

```r
log_ratio ~ Region (sum-coded) + s(depth, by = Region, k = 15)
          + s(dT, by = Ocean) + s(depth, by = dT_RS) + s(depth, by = dT_P)
          + s(ldist, by = Ocean) + s(depth, by = ld_RS) + s(depth, by = ld_P)
          + date and cast effects (anchored at 10 m, SDs by Ocean)
          + ar(time = depth, gr = cast_f, p = 1)
sigma ~ Region + s(depth, by = Region, k = 8)
family: student() (C1) or gaussian() (C2)
```

It saves the full posterior of the curves on a Region x 1 m depth grid: the typical cast, P(chl / surface > k) for k = 1.1x ... 50x, and the predictive quantiles of a new cast, at each cast's own distance and with every cast moved to 2 km from shore.

The first C1/C2 jobs (6 Dec, 57345856/7) used offset + slope date and cast effects. Round 13 showed that shape forces the spread between casts to be smallest at 80 m, so they were cancelled. `55_brms2.sh` in this folder is the installer that was run (offset + slope effects). The source in `src/` now defaults to `EFFECTS=bumps` (a smooth random profile per date and cast, as in mgcv round 14), with held-out scoring by Laplace + importance sampling. It is relaunched once round 14 confirms the effect shape.

## Round 3: BH7 (AR(1) date profiles over calendar day) ([round3](round3/))

`79_brms3.sh` / `80_brms3_status.sh`, source in [round3/src](round3/src/). The mgcv round 19 model BH7 in brms: Pacific and Equatorial date profiles follow an AR(1) over calendar day (range 7 days), written as custom Stan inside the threaded AR(1) code; Red Sea date profiles independent. Submitted 9 Dec (C1 Student-t, C2 Gaussian).

## Round 4: the simple mgcv winners, with a data-amount and run-length test ([round4](round4/))

`98_brms4.sh` / `99_brms4_status.sh`, source in [round4/src](round4/src/) (`brms4.R` = `p4_head.R` + `p_data.R` + `p4_model.R` + `p_thread.R` + `p4_run.R`; `assemble.sh` rebuilds the installer).

Gage (15 Dec) chose RR-R and RR-YR from mgcv rounds 23-25 and asked for brms fits of those and the other well-performing simple models, on 25 / 50 / 75 / 100% of the casts (several random cast subsets for the smaller amounts) and at several run lengths.

```r
log_ratio ~ Region (sum-coded) + s(depth, by = Region, k = 15)
          + dT term     (by Region: s(dT, by = Region) + s(depth, by = dTR1..8);  by Ocean: as round 2)
          + distance term (by Region: s(ldist, by = Region) + s(depth, by = ldR1..8); by Ocean: as round 2)
          + (0 + a10 || gr(date_f, by = Region))      # date offset anchored at 10 m, SD by Region (RR-O: by Ocean)
          [+ (0 + a10 || ry_f)]                        # RR-YR: Region x year offset
          + ar(time = depth, gr = cast_f, p = 1)
sigma ~ Region + s(depth, by = Region, k = 8)
family: gaussian() (as mgcv); no cast effects, no bumps
```

| Model | dT | distance | date SD |
|---|---|---|---|
| RR-R | Region | Region | Region |
| RR-YR | Region | Region | Region, + Region x year offset |
| RO-R | Region | Ocean | Region |
| OO-R | Ocean | Ocean | Region |
| RR-O | Region | Region | Ocean |

Fits: every model on all 1080 usable casts at 500 + 500, 1000 + 1000 and 2000 + 2000 warm-up + sampling iterations per chain; and on 75%, 50% and 25% of the casts (3 random subsets each, stratified by Region, the same subsets for every model) at 1000 + 1000. Each fit scores Gage's in-sample yardstick (mean |pred - obs| of P(> 1.5 ... 6x) for a new cast on a new date, by Region x 1 m depth) on its own casts, on the casts it did not see and on all casts, and saves typical-cast curves at own distance, 2 km and 5 km with peak ratio, depth, FWHM and integrated excess. A collate job compares the fits (stability against the 100% reference fit, yardstick by data amount, convergence by run length).

### Round 4, binned copy (`100_brms4_bins.sh` / `101_brms4_bins_status.sh`)

Gage (15 Dec): is the speed-up from binning worth it? The same 60 fits on each cast's 5 m and 10 m depth bins (mean log ratio per bin; dT and distance averaged), with the same cast subsets as the 1 m run and the same chains, threads and memory, plus bin-centre rows (thinning) for the all-cast 1000 + 1000 fits as a check of the averaging. Every score and curve is still computed on the 1 m data, with the AR(1) coefficient converted to one metre. The collate job reads the 1 m run too and reports wall and CPU hours, speed-up against each fit's 1 m twin, the yardstick, and the change from the 1 m reference fit. `98_brms4.sh` is the 1 m installer as run (brms4.R md5 d555b29a…, commit ea4fe0a); `src/` now builds the binned installer.
