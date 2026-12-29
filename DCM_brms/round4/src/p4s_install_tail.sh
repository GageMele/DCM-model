EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms4.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  brms4.R
SUMS
# task table: group, fit id, model, % of casts, subset seed, total iterations per chain, warm-up, bin width, bin method, AR form
: > "$run/tasks.tsv"
for m in $models; do
  printf "f100\t%s_f100_it500_b5gm_st\t%s\t100\t0\t1000\t500\t5\tgmean\tstat\n" "$m" "$m"
  printf "f25\t%s_f25_s1_it500_b5gm_st\t%s\t25\t1\t1000\t500\t5\tgmean\tstat\n" "$m" "$m"
  printf "f25\t%s_f25_s1_it500_b5gm\t%s\t25\t1\t1000\t500\t5\tgmean\tbrms\n" "$m" "$m"
  printf "f25\t%s_f25_s1_it500_st\t%s\t25\t1\t1000\t500\t1\tnone\tstat\n" "$m" "$m"
done >> "$run/tasks.tsv"
declare -A THR=( [100]=8 [25]=2 ) MEM=( [100]=64 [25]=24 )
groups=""
for f in 100 25; do
  gname=f$f; grep -P "^$gname\t" "$run/tasks.tsv" > "$run/tasks_$gname.tsv" || true; n=$(wc -l < "$run/tasks_$gname.tsv"); [ "$n" -gt 0 ] || continue
  t=${THR[$f]}; mem=${MEM[$f]}; groups="$groups $gname"
cat > "$run/fit_$gname.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4s-$gname
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=$((4*t))
#SBATCH --mem=${mem}G
#SBATCH --time=4-00:00:00
#SBATCH --array=1-$n
#SBATCH --output=$run/logs/${gname}_%a.log
source $run/ibex_environment.sh
source $run/settings.sh
IFS=\$'\t' read -r grp fit model frac seed iter warmup bin how arf < <(sed -n "\${SLURM_ARRAY_TASK_ID}p" $run/tasks_$gname.tsv)
ln -sf ${gname}_\${SLURM_ARRAY_TASK_ID}.log $run/logs/\$fit.log
export MODEL=\$model FIT_ID=\$fit FRAC=\$frac SEED=\$seed ITER=\$iter WARMUP=\$warmup BIN=\$bin BIN_HOW=\$how AR_FORM=\$arf THREADS=$t SAVE_DRAWS=0 MODE=\${MODE:-fit}
date -u; hostname; echo "fit \$fit: \$model, \$frac% of casts (subset \$seed), bin \$bin m (\$how), AR form \$arf, \$warmup + \$((iter-warmup)) iterations, $t threads x 4 chains"
Rscript --vanilla $run/brms4.R
date -u
EOF_SLURM
done
cat > "$run/collate.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4s-collate
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=$run/logs/collate_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
MODE=collate Rscript --vanilla $run/brms4.R
EOF_SLURM
echo "fits: $(wc -l < "$run/tasks.tsv")"; cut -f2 "$run/tasks.tsv" | sed 's/^/  /'
echo; echo "=== check on a compute node (srun; loads the data, bins it, writes the stationary-AR Stan code; nothing is fitted)"
if ! srun --partition=batch --job-name=dcm-b4s-check --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=01:00:00 \
  bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; source $run/settings.sh; DRY=1 BIN=5 BIN_HOW=gmean AR_FORM=stat Rscript --vanilla $run/brms4.R"; then
  echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms4_ar_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
ids=""
for g in $groups; do j=$(sbatch --parsable "$run/fit_$g.slurm"); echo "dcm-b4s-$g  array $j ($(wc -l < "$run/tasks_$g.tsv") fits)"; ids="$ids:$j"; done
c=$(sbatch --parsable --dependency=afterany$ids "$run/collate.slurm"); echo "dcm-b4s-collate $c (waits for these fits; compares with the binned and 1 m runs)"
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.18i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-b4s" | head -20 || true
echo "=== END. Progress: bash 106_brms4_arstat_status.sh   (re-collate now: COLLATE=1 bash 106_brms4_arstat_status.sh)"
