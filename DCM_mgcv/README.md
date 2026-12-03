# mgcv model rounds (2–3 December 2026)

After the [basics ladder](../DCM_basics/README.md), the model was built up in mgcv in five short rounds. Each round runs as one Slurm job of 15–80 minutes. Every round has three files:

- an installer (`NN_*.sh`) that embeds the R script, checks its md5, runs a data check (`DRY=1`) and submits the job;
- a read-only status script;
- the R script itself.

The installer is what Gage runs on Ibex. The final model came out of round 5.

| Folder | Job | What it tested | Outcome |
|---|---|---|---|
| [surface](surface/) | `dcm-surface` 56919002 | Why the original plot shows enhancement at 10 m; spread by depth, MLD-anchored effects, ordinal model | Ordinal model best on all probability scores |
| [round2](round2/) | `dcm-round2` 56933361 | dT, depth − MLD/2 curves, effects anchored at 10 m, spread by depth, ordinal | Anchoring at 10 m: +1,089 ± 412 elpd, surface 0.27 → 0.09 |
| [round3](round3/) | `dcm-round3` 56936210 | Anchoring fixes; MLD forms (none, ¼–1× MLD, log MLD, log(depth/MLD), dT axis, temperature) | No MLD best on probability scores; ordinal + anchored offset fixes the surface |
| [round4](round4/) | `dcm-round4` 56994258 | Ordinal without MLD and its variants; unseen dates | **Q1** wins: Brier 0.108 / 0.116 |
| [round5](round5/) | `dcm-round5` 57008274 | Q1 on all casts (**F1, final**); one binomial model per threshold | F1 kept; per-threshold models rejected |

## Final model (F1)

```r
# cat = enhancement bin 1..7 from chl_norm thresholds 0.5, 1, 2, 3, 4, 5 (1.5x ... 6x the surface value)
# a10 = pmin(pmax(depth - 10, 0) / 20, 1): 0 at the 10 m reference, 1 from 30 m
# dT  = surface (5-15 m median) temperature - temperature at depth
bam(cat ~ Region + s(depth, by = Region, k = 15, bs = "cr") +
      s(dT, k = 8, bs = "cr") + ti(depth, dT, k = c(10, 6), bs = "cr") +
      s(date_f, a10, bs = "re") + s(cast_f, a10, bs = "re"),
    family = ocat(R = 7), data = primary_p100_all, discrete = TRUE, method = "fREML")
```

It is fitted on 1,080 casts and 156 dates in about 3 minutes, and saved on Ibex as `round5/run_20261203T095216Z/results/F1_final_model.rds`. Probabilities for a new cast integrate out the new date and cast offsets with 20-node Gauss–Hermite quadrature (`exceed()` in `round5.R`).

The full report is [docs/STATUS_REPORT_20261203.md](../docs/STATUS_REPORT_20261203.md), the plots are in [results/20261203](../results/20261203/README.md), and the run log is [operations/RUN_LOG_20261202_20261203.md](../operations/RUN_LOG_20261202_20261203.md).

## Running a round

```bash
scp $HOME\Downloads\29_round5.sh $HOME\Downloads\30_round5_status.sh meleg@ilogin.ibex.kaust.edu.sa:/ibex/user/meleg/DCM_MODEL/
cd /ibex/user/meleg/DCM_MODEL && bash 29_round5.sh 2>&1 | tee logs/29_round5.txt
bash 30_round5_status.sh
```

The installers read the frozen shape150 split files (found via `logs/latest_family20_experiment.txt`) and the raw CTD csv (for temperature). Each one writes only to `<round>/run_<UTC>/` and records that path in `logs/latest_<round>_run.txt`.
