EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { rm -f "$run/brms4.R.new"; echo "embedded brms4.R corrupted (bad download?); nothing changed"; exit 1; }
__MD5__  brms4.R.new
SUMS
if ! cmp -s "$run/brms4.R" "$run/brms4.R.new"; then
  [ -f "$run/brms4_v1.R" ] || cp "$run/brms4.R" "$run/brms4_v1.R"
  mv -f "$run/brms4.R.new" "$run/brms4.R"; echo "installed fixed brms4.R (md5 __MD5__); old copy: brms4_v1.R"
else rm -f "$run/brms4.R.new"; echo "fixed brms4.R already installed"; fi
n=0
while IFS=$'\t' read -r grp fit model frac seed iter warmup bin how; do
  [ -f "$run/results/fits/$fit.rds" ] || continue
  [ -f "$run/results/diag/${fit}_diagnostics.csv" ] || continue      # fit finished (not still writing)
  idx=$(grep -n -P "^[^\t]*\t$fit\t" "$run/tasks_$grp.tsv" | cut -d: -f1)
  j=$(MODE=post sbatch --parsable --array="$idx" --cpus-per-task=2 --mem=64G --time=04:00:00 --job-name=dcm-b4b-post \
      --output="$run/logs/post_${fit}_%j.log" "$run/fit_$grp.slurm")
  echo "post rerun: $fit (job $j)"; n=$((n+1))
done < "$run/tasks.tsv"
echo "$n post reruns submitted (about 20 min each once they start)."
echo "When they are done: COLLATE=1 bash 101_brms4_bins_status.sh, then send results/collate_summary.txt and results/brms4_summary.zip"
