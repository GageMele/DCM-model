#!/bin/bash
# Drop-one / add-one covariate test with boosted trees (9 Dec 2026), the companion of 73_trees.sh. Answers "does
# covariate group X add skill?", which importance scores cannot (they share credit among correlated covariates).
#   drop-one  all candidate drivers (FULL = tier T3: B's covariates + CTD physics + time/place + surface chl), minus one
#             group at a time (distance, dT, temperature, MLD, stratification, salinity/N2, ENSO, season/year,
#             location, surface chl)
#   add-one   B's covariates (T0) plus one group at a time
# 20 variants x 2 fold schemes (round 17 date / cruise folds) x 5 folds = 200 mean-model fits (xgboost, as in 73),
# scored by the paired change in RMSE of the log ratio on the same held-out rows. Full method: end of ablate.R.
# What runs where: login node = set-up, md5 check, (xgboost source download if 73 has not installed it), sbatch;
# srun = xgboost compile if needed, the audit (fold check against round 17); sbatch = dcm-trees-ab array of 200
# (8 CPUs, 32 GB, <= 6 h; expect a few minutes each) + dcm-trees-abc combine (afterany).
# Writes only to trees/ablate_<UTC>. Options: CV_K=5, DRY_ONLY=1 (stop after the audit), FORCE_XGB=1.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found; nothing created"; exit 1; }
[ -f "$data/primary_p100_all.rds" ] || { echo "missing $data/primary_p100_all.rds; nothing created"; exit 1; }
K=${CV_K:-5}; nab=$((20*2*K))
run="$root/trees/ablate_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"; echo "fits:     $nab"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/ablate.R" <<'EOF_R'
__ABLATE_R__
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded ablate.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  ablate.R
SUMS
source "$run/ibex_environment.sh" >/dev/null 2>&1

# ---------------------------------------------------------------- xgboost: install into the project R library if missing
# The library is the first .libPaths() entry of the R module (here /ibex/user/meleg/DCM_MODEL/software/R-4.5, where
# priorsense went on 5 Dec). Sources of xgboost and any missing dependency are downloaded on the login node into a
# local CRAN-like folder; the compile and install run in a short srun job, so they do not depend on internet access
# from compute nodes.
lib=$(Rscript --vanilla -e 'cat(.libPaths()[1])')
have=$(Rscript --vanilla -e 'cat(if(requireNamespace("xgboost",quietly=TRUE))as.character(packageVersion("xgboost")) else "no")')
if [ "$have" != no ] && [ "${FORCE_XGB:-0}" != 1 ]; then
  echo "xgboost $have already installed"
else
  pk="$root/software/src_pkgs_xgboost"; mkdir -p "$pk/src/contrib"
  echo; echo "=== downloading xgboost sources (and missing dependencies) to $pk"
  Rscript --vanilla -e 'r<-"https://cloud.r-project.org";ap<-available.packages(repos=r,type="source")
    need<-c(tools::package_dependencies("xgboost",db=ap,recursive=TRUE)[[1]],"xgboost")
    need<-c(intersect(setdiff(need,c(rownames(installed.packages()),"xgboost")),rownames(ap)),"xgboost")
    cat("to install:",need,"\n");download.packages(need,destdir="'"$pk"'/src/contrib",repos=r,type="source")
    tools::write_PACKAGES("'"$pk"'/src/contrib",type="source")'
  echo "=== compiling and installing xgboost (srun, 4 CPUs, up to 1 h)"
  srun -p batch -c 4 --mem=16G --time=01:00:00 -J dcm-trees-inst bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; MAKEFLAGS=-j4 Rscript --vanilla -e 'install.packages(\"xgboost\",repos=\"file://$pk\",type=\"source\",Ncpus=4);cat(\"xgboost\",as.character(packageVersion(\"xgboost\")),\"installed\n\")'" 2>&1 | tail -20
  [ -d "$lib/xgboost" ] || { echo "XGBOOST INSTALL FAILED: nothing submitted. Paste this output to Claude."; exit 2; }
fi

# ---------------------------------------------------------------- Slurm scripts
common="export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results CV_K=$K"
cat > "$run/run_ablate.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees-ab
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=0-$((nab-1))
#SBATCH --output=$run/ab_%a_%A.log
source $run/ibex_environment.sh
$common MODE=ablate NTHREADS=8
Rscript --vanilla $run/ablate.R
EOF_SLURM
cat > "$run/run_ablate_combine.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees-abc
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=$run/ablate_combine_%j.log
source $run/ibex_environment.sh
$common MODE=ablate_combine NTHREADS=2
Rscript --vanilla $run/ablate.R
EOF_SLURM

# ---------------------------------------------------------------- audit (srun; nothing fitted) and fold check
echo; echo "=== audit: covariates, fold check (srun, 2 CPUs, up to 30 min; nothing is fitted)"
if ! srun -p batch -c 2 --mem=48G --time=00:30:00 -J dcm-trees-audit bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; $common MODE=audit NTHREADS=2; Rscript --vanilla $run/ablate.R" 2>&1 | tee "$run/audit.log"; then
  echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
grep -q "AUDIT OK" "$run/audit.log" || { echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3; }
r17=$(cat logs/latest_round17_run.txt 2>/dev/null || true)
if [ -n "$r17" ] && [ -f "$r17/r17_audit.log" ]; then
  a=$(grep "Fold check" "$run/audit.log" | sed 's/^.*Fold check, \([a-z]*\) scheme.*held-out casts/\1 held-out casts/')
  b=$(grep "Fold check" "$r17/r17_audit.log" | sed 's/^.*Fold check, \([a-z]*\) scheme.*held-out casts/\1 held-out casts/')
  if [ "$a" = "$b" ]; then echo "Fold check: identical to the round 17 audit ($r17)"
  else echo "FOLDS DIFFER from round 17 ($r17/r17_audit.log): nothing submitted. Paste this output to Claude."; echo "ablate: $a"; echo "r17:    $b"; exit 4; fi
else echo "WARNING: no round 17 audit log found, folds not compared"; fi
echo "$run" > logs/latest_trees_ablate_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }

# ---------------------------------------------------------------- submit
echo; echo "=== submitting $nab fits and the combine step"
arr=$(sbatch --parsable "$run/run_ablate.slurm")
sbatch --dependency=afterany:$arr "$run/run_ablate_combine.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-trees-ab,dcm-trees-abc -o "%.18i %.14j %.9T %.10M %.6C %R" | head -8 || true
echo "=== END. Progress: bash 78_trees_ablation_status.sh"
