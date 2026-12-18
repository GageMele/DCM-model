EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { rm -f "$run/brms4.R.new"; echo "embedded brms4.R corrupted (bad download?); nothing changed"; exit 1; }
__MD5__  brms4.R.new
SUMS
if ! cmp -s "$run/brms4.R" "$run/brms4.R.new"; then
  [ -f "$run/brms4_v1.R" ] || cp "$run/brms4.R" "$run/brms4_v1.R"
  mv -f "$run/brms4.R.new" "$run/brms4.R"; echo "installed fixed brms4.R (md5 __MD5__); old copy: brms4_v1.R"
else rm -f "$run/brms4.R.new"; echo "fixed brms4.R already installed"; fi
# Fix time = when the fixed script was first installed (brms4_v1.R is created at that moment). A fit's scores are
# current when its fit job, or a later post rerun that finished ("post done"), started after that time.
fixt=$(stat -c %Y "$run/brms4_v1.R" 2>/dev/null || date +%s)
echo "fix installed: $(date -u -d @$fixt '+%Y-%m-%d %H:%M UTC')"
# job start = the first "date -u" line of its log (module messages from ibex_environment.sh can come before it)
started_after() { local t; t=$(grep -m1 -E '^[A-Z][a-z]{2} [A-Z][a-z]{2} +[0-9]{1,2} [0-9]{2}:[0-9]{2}:[0-9]{2}' "$1" 2>/dev/null); [ -n "$t" ] || return 1
  t=$(date -d "$t" +%s 2>/dev/null) || return 1; [ "$t" -ge "$fixt" ]; }
n=0; ok=0; run_=0
while IFS=$'\t' read -r grp fit model frac seed iter warmup bin how; do
  if [ ! -f "$run/results/fits/$fit.rds" ] || [ ! -f "$run/results/diag/${fit}_diagnostics.csv" ]; then   # not fitted yet (or still writing)
    [ -e "$run/logs/$fit.log" ] && run_=$((run_+1)); continue; fi
  cur=0; [ -f "$run/results/diag/${fit}_gap.csv" ] && started_after "$run/logs/$fit.log" && cur=1
  if [ $cur = 0 ]; then for f in "$run"/logs/post_${fit}_*.log; do [ -f "$f" ] && grep -q "post done" "$f" && started_after "$f" && cur=1; done; fi
  if [ $cur = 1 ]; then ok=$((ok+1)); continue; fi
  if squeue -h -u "${USER:-$(whoami)}" -n dcm-b4b-post -o "%j %k" 2>/dev/null | grep -q " $fit\$"; then echo "post rerun already queued: $fit"; continue; fi
  idx=$(grep -n -P "^[^\t]*\t$fit\t" "$run/tasks_$grp.tsv" | cut -d: -f1)
  j=$(MODE=post sbatch --parsable --array="$idx" --cpus-per-task=2 --mem=64G --time=04:00:00 --job-name=dcm-b4b-post --comment="$fit" \
      --output="$run/logs/post_${fit}_%j.log" "$run/fit_$grp.slurm")
  echo "post rerun: $fit (job $j)"; n=$((n+1))
done < "$run/tasks.tsv"
echo "finished fits already scored with the fixed script: $ok; post reruns submitted now: $n (about 20 min each once they start)"
echo "Fits still running that started before the fix will need this script again once they finish (it only reruns what is stale)."
echo "When the reruns are done: COLLATE=1 bash 101_brms4_bins_status.sh, then send results/collate_summary.txt and results/brms4_summary.zip"
