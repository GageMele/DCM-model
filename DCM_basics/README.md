# DCM_basics: back-to-basics model ladder (mgcv)

The plan and reasoning are in [docs/RESTART_FROM_BASICS.md](../docs/RESTART_FROM_BASICS.md).

| File | Role |
|---|---|
| `basics_ladder.R` | Fits and scores every model in sequence; resumes where it stopped. The header lists all settings |
| `19_basics_ladder.sh` | Installer. It creates `basics/run_<stamp>/` on Ibex with the R script (md5-checked), runs a data check on the login node (loads the frozen splits, joins temperature, lists the models; fits nothing), then submits one Slurm job: 16 CPUs, 96 GB, up to 2 days, name `dcm-basics` |
| `20_basics_status.sh` | Read-only: job state, log tail, results table so far |

## Run on Ibex

```bash
cd /ibex/user/meleg/DCM_MODEL && bash 19_basics_ladder.sh 2>&1 | tee logs/19_basics_ladder.txt
bash 20_basics_status.sh                    # progress and results so far
```

If the job stops (time limit, outage), resubmit the same run and it continues from the next unscored model:

```bash
sbatch $(cat logs/latest_basics_run.txt)/run_ladder.slurm
```

Run a subset with `ONLY=A0t,B2,C6` in the environment (edit `run_ladder.slurm`).

## Inputs

- **Frozen splits:** read from the shape150 data folder, found through `logs/latest_family20_experiment.txt`. The files are `primary_p75_frozen`, `primary_p20_frozen`, `date_blocked_p20_repeat_20261022`, `primary_validation`, `primary_reserve`, `date_blocked_validation` and `date_blocked_reserve`.
- **Raw CTD file:** `data/raw/CTD_NOAA_WHOI_KAUST.csv`, used for temperature only. The installer searches the project folder if it isn't at that path. Without it, the two temperature models are skipped and everything else runs.

## Outputs (`basics/run_<stamp>/results/`)

| File | Contents |
|---|---|
| `models.tsv` | Every model's id, step, training set, family and formula |
| `results.csv` | One row per model × held-out set: fit time, edf, AIC, deviance explained, nu, sigma, random-effect SDs, elpd_cast, rmse, mae, cov90, dcm_mae, peak_mae |
| `summary.csv` | Validation and reserve side by side |
| `casts/<id>_<set>.csv` | Per-cast scores (elpd, RMSE, observed vs predicted DCM depth and peak, coverage, which effects were new), for per-cast and per-region follow-up and paired comparisons |
| `fits/` | Saved fitted objects for C6, E1 and P4 (`SAVE_FITS`) |

## Checks done before delivery

- The whole ladder (29 models including E1, P5 and U4) ran end-to-end on a synthetic dataset with the same columns and file names. The data check, installer (with mocked Slurm) and status script were tested the same way.
- The cast-integration quadrature matched exact 2-D grid integration to within 1e-5 for Student-t (nu 3–8) and Gaussian residuals, including a model with no slope effect.
- mgcv's random-effect SDs (`sqrt(sig2 / sp)`) were checked against known simulated values.
