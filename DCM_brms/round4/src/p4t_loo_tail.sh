# fits to score: FITS="..." or, by default, every finished all-cast (100%) fit without a LOO result yet (ALL=1: subsets too)
if [ "${COLLATE:-0}" = 1 ]; then
  cat > "$run/collate_tools.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4-collate
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=$run/logs/collate_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
MODE=collate Rscript --vanilla $run/brms4_tools.R
EOF_SLURM
  j=$(sbatch --parsable "$run/collate_tools.slurm"); echo "collate (with the LOO table): job $j; when it has finished: cat $run/results/collate_summary.txt"; exit 0; fi
fits=${FITS:-$(awk -F'\t' -v all="${ALL:-0}" '(all==1 || $4==100){print $2}' "$run/tasks.tsv")}
n=0
for fit in $fits; do
  [ -f "$run/results/fits/$fit.rds" ] && [ -f "$run/results/diag/${fit}_diagnostics.csv" ] || { [ -n "${FITS:-}" ] && echo "not finished yet: $fit"; continue; }
  if [ -f "$run/results/diag/${fit}_loo.csv" ] && [ "${REDO:-0}" != 1 ]; then echo "LOO already done: $fit"; continue; fi
  if queued dcm-b4-loo "$fit"; then echo "LOO already queued: $fit"; continue; fi
  j=$(sbatch --parsable --export=ALL,FIT="$fit",MODE=loo --job-name=dcm-b4-loo --comment="$fit" --cpus-per-task=8 --mem=128G --time=12:00:00 \
      --output="$run/logs/loo_${fit}_%j.log" "$run/tools.slurm")
  echo "LOO: $fit (job $j)"; n=$((n+1))
done
echo "LOO jobs submitted: $n (each a few hours: log-likelihood of every cast for every draw, then PSIS-LOO)"
echo "Progress: squeue --me | grep loo ; logs: $run/logs/loo_<fit>_<job>.log"
echo "When done: COLLATE=1 bash 109_brms4_loo.sh, then send $run/results/collate_summary.txt (LOO table near the end)"
