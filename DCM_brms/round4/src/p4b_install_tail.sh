EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms4.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  brms4.R
SUMS
# task table: group, fit id, model, % of casts, subset seed, total iterations per chain, warm-up, bin width, bin method
: > "$run/tasks.tsv"
for w in $widths; do
  for m in $models; do for it in $iters; do printf "w%sf100\t%s_f100_it%d_b%sgm\t%s\t100\t0\t%d\t%d\t%s\tgmean\n" "$w" "$m" "$it" "$w" "$m" $((2*it)) "$it" "$w"; done; done >> "$run/tasks.tsv"
  if [ "$mid" = 1 ]; then for m in $models; do printf "w%sf100\t%s_f100_it1000_b%smid\t%s\t100\t0\t2000\t1000\t%s\tmid\n" "$w" "$m" "$w" "$m" "$w"; done >> "$run/tasks.tsv"; fi
  for f in $fracs; do for m in $models; do for s in $seeds; do printf "w%sf%d\t%s_f%d_s%d_b%sgm\t%s\t%d\t%d\t%d\t%d\t%s\tgmean\n" "$w" "$f" "$m" "$f" "$s" "$w" "$m" "$f" "$s" $((2*subit)) "$subit" "$w"; done; done; done >> "$run/tasks.tsv"
done
declare -A THR=( [100]=8 [75]=6 [50]=4 [25]=2 ) MEM=( [100]=64 [75]=48 [50]=32 [25]=24 )
groups=""
for w in $widths; do for f in 100 $fracs; do
  gname=w${w}f$f; grep -P "^$gname\t" "$run/tasks.tsv" > "$run/tasks_$gname.tsv" || true; n=$(wc -l < "$run/tasks_$gname.tsv"); [ "$n" -gt 0 ] || continue
  t=${THR[$f]:-4}; mem=${MEM[$f]:-48}; sd=$([ "$f" = 100 ] && echo 1 || echo 0); groups="$groups $gname"
cat > "$run/fit_$gname.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4b-$gname
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=$((4*t))
#SBATCH --mem=${mem}G
#SBATCH --time=14-00:00:00
#SBATCH --array=1-$n
#SBATCH --output=$run/logs/${gname}_%a.log
source $run/ibex_environment.sh
source $run/settings.sh
IFS=\$'\t' read -r grp fit model frac seed iter warmup bin how < <(sed -n "\${SLURM_ARRAY_TASK_ID}p" $run/tasks_$gname.tsv)
ln -sf ${gname}_\${SLURM_ARRAY_TASK_ID}.log $run/logs/\$fit.log
export MODEL=\$model FIT_ID=\$fit FRAC=\$frac SEED=\$seed ITER=\$iter WARMUP=\$warmup BIN=\$bin BIN_HOW=\$how THREADS=$t SAVE_DRAWS=$sd MODE=\${MODE:-fit}
date -u; hostname; echo "fit \$fit: \$model, \$frac% of casts (subset \$seed), \$bin m bins (\$how), \$warmup + \$((iter-warmup)) iterations, $t threads x 4 chains"
Rscript --vanilla $run/brms4.R
date -u
EOF_SLURM
done; done
cat > "$run/collate.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4b-collate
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
echo "fits: $(wc -l < "$run/tasks.tsv")"
first=$(head -1 "$run/tasks.tsv" | cut -f8)
echo; echo "=== check on a compute node (srun; loads the data, bins it, writes the Stan code; nothing is fitted)"
if ! srun --partition=batch --job-name=dcm-b4b-check --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=01:00:00 \
  bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; source $run/settings.sh; DRY=1 BIN=$first BIN_HOW=gmean Rscript --vanilla $run/brms4.R"; then
  echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms4_bins_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
ids=""
for g in $groups; do j=$(sbatch --parsable "$run/fit_$g.slurm"); echo "dcm-b4b-$g  array $j ($(wc -l < "$run/tasks_$g.tsv") fits)"; ids="$ids:$j"; done
c=$(sbatch --parsable --dependency=afterany$ids "$run/collate.slurm"); echo "dcm-b4b-collate $c (waits for all binned fits; compares with the 1 m run)"
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.18i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-b4b" | head -20 || true
echo "=== END. Progress: bash 101_brms4_bins_status.sh   (re-collate now: COLLATE=1 bash 101_brms4_bins_status.sh)"
