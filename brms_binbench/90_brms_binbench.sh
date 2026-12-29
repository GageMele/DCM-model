#!/bin/bash
# brms depth-thinning speed test (14 Dec; Gage: does binning make brms faster?). mgcv round 22 showed binning does
# not speed up mgcv and does not hurt the fit to the 1 m data; bin-centre rows kept the surface right, mean/median
# bins made it too tight. In brms the cost does scale with rows, so this times BH7 (brms round 3 code, the same
# brms2.R as the running brms3 fits, unchanged) on the 75% training casts thinned to one row every THIN m
# (THIN = 1, 2, 5, 10: every row / 10, 12, 14 ... / 10, 15, 20 ... / 10, 20, ... 150 m, i.e. one row per bin),
# for C1 (Student-t) and C2 (Gaussian). Each job: 1 chain x 10 threads (10 CPUs), short run (75 warm-up + 50 draws,
# tree depth 10, as the 7 Dec speed test), reports seconds per 1000 gradient steps, mean tree depth and a full-run
# guess. Nothing runs on the login node: the check runs via srun. Writes only to brms3/binbench_<UTC>.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_brms3_run.txt)
[ -f "$src/brms2.R" ] && [ -f "$src/settings.sh" ] && [ -f "$src/ibex_environment.sh" ] || { echo "brms3 run folder not found ($src)"; exit 1; }
(cd "$src" && md5sum -c --quiet) <<'SUMS' || { echo "brms3 brms2.R is not the expected version; nothing created"; exit 1; }
87f794551e1343c27684a44dca6bbedf  brms2.R
SUMS
run=$root/brms3/binbench_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$run/logs"
cp "$src/brms2.R" "$src/ibex_environment.sh" "$run/"
{ cat "$src/settings.sh"; echo "export OUT_DIR=$run/results FINAL=0 BACKEND=cmdstanr CHAINS=1 THREADS=10 ITER=125 WARMUP=75 TREEDEPTH=10 BENCH=1"; } > "$run/settings.sh"
echo "run dir:  $run   (brms2.R copied from $src)"
for m in C1 C2; do for t in 1 2 5 10; do
cat > "$run/bench_${m}_thin$t.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-binb-$m-$t
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=$run/logs/${m}_thin${t}_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
export MODEL=$m MODE=fit THIN=$t TAG=_thin$t
date -u; hostname
Rscript --vanilla $run/brms2.R
date -u
EOF_SLURM
done; done
cat > "$run/collate.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-binb-comb
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=$run/logs/collate_%j.log
source $run/ibex_environment.sh
Rscript --vanilla - "$run/results/diag" <<'EOF_C'
options(width=250);a<-commandArgs(TRUE);f<-list.files(a[1],"_bench_thin[0-9]+\\\\.csv\$",full.names=TRUE)
if(!length(f)){cat("no finished timings\n");quit(save="no")}
b<-do.call(rbind,lapply(f,read.csv));b\$thin<-as.integer(sub("^.*_thin([0-9]+)\\\\.csv\$","\\\\1",basename(f)));b<-b[order(b\$model,b\$thin),]
b\$steps_per_draw<-round(b\$leapfrog_per_chain/(b\$iter-b\$warmup),1)
b\$min_per_100_draws<-round(b\$sampling_min_mean/(b\$iter-b\$warmup)*100,1)
b\$full_run_days_guess<-round(2000*b\$steps_per_draw*b\$sec_per_1000_leapfrog/1000/86400,1)   # 2000 iterations at this step count (warm-up trees are longer)
for(m in unique(b\$model)){x<-b[b\$model==m,];r<-x[x\$thin==1,];if(nrow(r)){x\$speedup_per_step<-round(r\$sec_per_1000_leapfrog[1]/x\$sec_per_1000_leapfrog,1)
  x\$speedup_per_draw<-round(r\$min_per_100_draws[1]/x\$min_per_100_draws,1)}
  print(x[,intersect(c("model","thin","rows","casts","sec_per_1000_leapfrog","speedup_per_step","mean_treedepth","steps_per_draw","min_per_100_draws","speedup_per_draw","warmup_min_mean","wall_min","full_run_days_guess","node","cpu"),names(x))],row.names=FALSE)}
cat("COLLATE DONE\n")
EOF_C
EOF_SLURM
echo; echo "=== check on a compute node via srun (loads the data thinned to 5 m, writes the Stan code; nothing is fitted)"
if ! srun --partition=batch --job-name=dcm-binb-check --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=00:45:00 \
  bash -c "source '$run/ibex_environment.sh' >/dev/null 2>&1; source '$run/settings.sh'; DRY=1 MODEL=C2 THIN=5 Rscript --vanilla '$run/brms2.R'" 2>&1 | tee "$run/check.log"; then
  echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
grep -q "DRY run OK" "$run/check.log" || { echo "CHECK did not finish: nothing submitted. Paste this output to Claude."; exit 3; }
echo "$run" > logs/latest_brms_binbench_run.txt
echo; echo "=== submitting 8 timing jobs (C1, C2 x every 1, 2, 5, 10 m) + a summary job"
ids=""
for m in C1 C2; do for t in 1 2 5 10; do j=$(sbatch --parsable "$run/bench_${m}_thin$t.slurm"); echo "$m thin $t: $j"; ids="$ids:$j"; done; done
sbatch --dependency=afterany$ids "$run/collate.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-binb" || true
echo "=== END. Expect hours (thinned) to ~1-2 days (every 1 m row). Progress: bash 91_brms_binbench_status.sh"
