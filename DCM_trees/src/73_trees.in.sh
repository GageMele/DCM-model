#!/bin/bash
# Boosted-tree covariate benchmark (9 Dec 2026). Do the covariates of model B capture the predictable signal in
# log(chl / surface chl), or does B miss structure (in its form, or in covariates it does not use)?
# xgboost trees in 5 cumulative covariate tiers (T0 = B's covariates; T1 + CTD physics; T2 + time/place; T3 + surface
# chl; T4 + dissolved oxygen) are scored against a refit of B on exactly the round 17 folds (date folds seed 1001,
# cruise folds seed 2001; pool primary_p100_all, 1080 casts), with the same pointwise metrics (RMSE, pinball loss,
# interval coverage, per-cast DCM peak / depth / excess error, per-cruise peaks). Full method: header of trees.R.
#
# What runs where (Ibex rule: no computation on the login node):
#   login node   folder set-up, the md5 check, downloading package sources (file transfer only), sbatch
#   srun (short) install xgboost from the downloaded sources if it is missing (4 CPUs, <= 1 h); the audit
#                (feature coverage + fold check, nothing fitted; 2 CPUs, <= 30 min). The fold check must equal the
#                round 17 audit line for line, else nothing is submitted.
#   sbatch       dcm-trees      array of 55 tree tasks (5 tiers x 2 schemes x 5 folds + 5 full-data explanation fits;
#                               8 CPUs, 32 GB, <= 12 h; expect minutes each)
#                dcm-trees-b    array of 10 B refits (2 schemes x 5 folds; 16 CPUs, 128 GB, <= 1 day; ~15-35 min
#                               each as in round 17), skipped with SKIP_B=1
#                dcm-trees-comb combine, starts when both arrays end (2 CPUs, 32 GB, <= 2 h)
# Writes only to trees/<new run folder>. Options: TIERS=T0,T1,T2,T3,T4  CV_K=5  SKIP_B=1  DRY_ONLY=1 (stop after the audit)
# FORCE_XGB=1 (reinstall xgboost from CRAN even if one is installed).
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
src=$(cat logs/latest_family20_experiment.txt)              # same data and environment as rounds 15-17
data=$(readlink -f "$src/data")
ctd=${CTD_INPUT:-$root/data/raw/CTD_NOAA_WHOI_KAUST.csv}
[ -f "$ctd" ] || ctd=$(find "$root" -maxdepth 4 -name 'CTD_NOAA_WHOI_KAUST.csv' 2>/dev/null | head -1 || true)
[ -n "$ctd" ] && [ -f "$ctd" ] || { echo "raw CTD csv not found; nothing created"; exit 1; }
[ -f "$data/primary_p100_all.rds" ] || { echo "missing $data/primary_p100_all.rds; nothing created"; exit 1; }
K=${CV_K:-5}; tiers=${TIERS:-T0,T1,T2,T3,T4}; nt=$(echo "$tiers" | tr ',' '\n' | grep -c .)
ntree=$((nt*2*K+nt)); nb=$((2*K))
run="$root/trees/run_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -p "$run/results"
echo; echo "data:     $data"; echo "raw CTD:  $ctd"; echo "run dir:  $run"; echo "tiers:    $tiers ($ntree tree tasks, $nb B refits)"
cp "$src/ibex_environment.sh" "$run/ibex_environment.sh"
cat > "$run/trees.R" <<'EOF_R'
__TREES_R__
EOF_R
(cd "$run" && md5sum -c --quiet) <<'SUMS' || { echo "embedded trees.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  trees.R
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
common="export DATA_DIR=$data CTD_INPUT=$ctd OUT_DIR=$run/results CV_K=$K TIERS=$tiers"
cat > "$run/run_tree.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=0-$((ntree-1))
#SBATCH --output=$run/tree_%a_%A.log
source $run/ibex_environment.sh
$common MODE=tree NTHREADS=8
Rscript --vanilla $run/trees.R
EOF_SLURM
cat > "$run/run_b.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees-b
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --array=0-$((nb-1))
#SBATCH --output=$run/b_%a_%A.log
source $run/ibex_environment.sh
$common MODE=b NTHREADS=16
Rscript --vanilla $run/trees.R
EOF_SLURM
cat > "$run/run_combine.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-trees-comb
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=$run/combine_%j.log
source $run/ibex_environment.sh
$common MODE=combine NTHREADS=2
Rscript --vanilla $run/trees.R
EOF_SLURM

# ---------------------------------------------------------------- audit (srun; nothing fitted)
echo; echo "=== audit: tree covariates, coverage, fold check (srun, 2 CPUs, up to 30 min; nothing is fitted)"
if ! srun -p batch -c 2 --mem=48G --time=00:30:00 -J dcm-trees-audit bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; $common MODE=audit NTHREADS=2; Rscript --vanilla $run/trees.R" 2>&1 | tee "$run/audit.log"; then
  echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3
fi
grep -q "AUDIT OK" "$run/audit.log" || { echo "AUDIT FAILED: nothing submitted. Paste this output to Claude."; exit 3; }
# The folds must be those of round 17: compare the fold-check lines with the round 17 audit log.
r17=$(cat logs/latest_round17_run.txt 2>/dev/null || true)
if [ -n "$r17" ] && [ -f "$r17/r17_audit.log" ]; then
  a=$(grep "Fold check" "$run/audit.log" | sed 's/^.*Fold check, \([a-z]*\) scheme.*held-out casts/\1 held-out casts/')
  b=$(grep "Fold check" "$r17/r17_audit.log" | sed 's/^.*Fold check, \([a-z]*\) scheme.*held-out casts/\1 held-out casts/')
  if [ "$a" = "$b" ]; then echo "Fold check: identical to the round 17 audit ($r17)"
  else echo "FOLDS DIFFER from round 17 ($r17/r17_audit.log): nothing submitted. Paste this output to Claude."; echo "trees: $a"; echo "r17:   $b"; exit 4; fi
else echo "WARNING: no round 17 audit log found, folds not compared"; fi
echo "$run" > logs/latest_trees_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }

# ---------------------------------------------------------------- submit
echo; echo "=== submitting $ntree tree tasks$([ "${SKIP_B:-0}" = 1 ] && echo "" || echo ", $nb B refits") and the combine step"
arr=$(sbatch --parsable "$run/run_tree.slurm"); dep="afterany:$arr"
if [ "${SKIP_B:-0}" != 1 ]; then barr=$(sbatch --parsable "$run/run_b.slurm"); dep="$dep:$barr"; fi
sbatch --dependency=$dep "$run/run_combine.slurm"
sleep 3; squeue -u "${USER:-$(whoami)}" -n dcm-trees,dcm-trees-b,dcm-trees-comb -o "%.18i %.14j %.9T %.10M %.6C %R" || true
echo "=== END. Progress: bash 74_trees_status.sh"
