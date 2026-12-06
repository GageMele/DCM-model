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
