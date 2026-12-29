EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms4.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  brms4.R
SUMS
# task tables: group, fit id, model, % of casts, subset seed, total iterations per chain, warm-up
: > "$run/tasks.tsv"
for m in $models; do for it in $iters; do printf "f100\t%s_f100_it%d\t%s\t100\t0\t%d\t%d\n" "$m" "$it" "$m" $((2*it)) "$it"; done; done >> "$run/tasks.tsv"
for f in $fracs; do for m in $models; do for s in $seeds; do printf "f%d\t%s_f%d_s%d\t%s\t%d\t%d\t%d\t%d\n" "$f" "$m" "$f" "$s" "$m" "$f" "$s" $((2*subit)) "$subit"; done; done; done >> "$run/tasks.tsv"
declare -A THR=( [100]=8 [75]=6 [50]=4 [25]=2 ) MEM=( [100]=64 [75]=48 [50]=32 [25]=24 )
groups=""
for f in 100 $fracs; do
  grep -P "^f$f\t" "$run/tasks.tsv" > "$run/tasks_f$f.tsv" || true; n=$(wc -l < "$run/tasks_f$f.tsv"); [ "$n" -gt 0 ] || continue
  t=${THR[$f]:-4}; mem=${MEM[$f]:-48}; sd=$([ "$f" = 100 ] && echo 1 || echo 0); groups="$groups $f"
cat > "$run/fit_f$f.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-b4-f$f
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=$((4*t))
#SBATCH --mem=${mem}G
#SBATCH --time=14-00:00:00
#SBATCH --array=1-$n
#SBATCH --output=$run/logs/f${f}_%a.log
source $run/ibex_environment.sh
source $run/settings.sh
IFS=\$'\t' read -r grp fit model frac seed iter warmup < <(sed -n "\${SLURM_ARRAY_TASK_ID}p" $run/tasks_f$f.tsv)
ln -sf f${f}_\${SLURM_ARRAY_TASK_ID}.log $run/logs/\$fit.log
export MODEL=\$model FIT_ID=\$fit FRAC=\$frac SEED=\$seed ITER=\$iter WARMUP=\$warmup THREADS=$t SAVE_DRAWS=$sd MODE=\${MODE:-fit}
date -u; hostname; echo "fit \$fit: \$model, \$frac% of casts (subset \$seed), \$warmup + \$((iter-warmup)) iterations, $t threads x 4 chains"
Rscript --vanilla $run/brms4.R
date -u
EOF_SLURM
done
cat > "$run/collate.slurm" <<EOF_SLURM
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
MODE=collate Rscript --vanilla $run/brms4.R
EOF_SLURM
echo "fits: $(wc -l < "$run/tasks.tsv") (100%: $(grep -c -P '^f100\t' "$run/tasks.tsv"))"
dfr=$(echo $fracs | awk '{print $NF}'); dfr=${dfr:-100}; dse=$(echo $seeds | awk '{print $1}'); dse=${dse:-0}
echo; echo "=== subsets + check on a compute node (srun; loads the data, writes the subsets and the Stan code; nothing is fitted)"
if ! srun --partition=batch --job-name=dcm-b4-check --nodes=1 --ntasks=1 --cpus-per-task=2 --mem=32G --time=01:00:00 \
  bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; source $run/settings.sh; export FRACS='$fracs' SEEDS='$seeds'; MODE=subsets Rscript --vanilla $run/brms4.R && DRY=1 FRAC=$dfr SEED=$dse Rscript --vanilla $run/brms4.R"; then
  echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms4_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
ids=""
for f in $groups; do j=$(sbatch --parsable "$run/fit_f$f.slurm"); echo "dcm-b4-f$f  array $j ($(wc -l < "$run/tasks_f$f.tsv") fits)"; ids="$ids:$j"; done
c=$(sbatch --parsable --dependency=afterany$ids "$run/collate.slurm"); echo "dcm-b4-collate $c (waits for all fits)"
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.18i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-b4" | head -20 || true
echo "=== END. Fits take hours to days. Progress: bash 99_brms4_status.sh"
