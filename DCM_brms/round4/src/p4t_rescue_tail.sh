# fits that stopped (time limit) after warm-up: no saved fit, CmdStan CSV files present, task no longer running
running=$(squeue -h -u "${USER:-$(whoami)}" -r -o "%j %K" 2>/dev/null || true)
min=${RESCUE_MIN_DRAWS:-50}; n=0
while IFS=$'\t' read -r grp fit model frac seed iter warmup; do
  [ -n "${FITS:-}" ] && ! grep -qw -- "$fit" <<< "$FITS" && continue
  [ -f "$run/results/fits/$fit.rds" ] && continue
  csv="$run/results/fits/${fit}_csv"; ls "$csv"/*.csv >/dev/null 2>&1 || continue
  idx=$(grep -n -P "^[^\t]*\t$fit\t" "$run/tasks_$grp.tsv" | cut -d: -f1)
  if grep -qx "dcm-b4-$grp $idx" <<< "$running"; then echo "still running: $fit"; continue; fi
  if queued dcm-b4-rescue "$fit"; then echo "rescue already queued: $fit"; continue; fi
  d=$(for f in $(ls -t "$csv"/*.csv | head -4); do echo $(( $(grep -vc '^#' "$f") - 2 )); done | tr '\n' ' ')
  best=$(tr ' ' '\n' <<< "$d" | sort -n | tail -1)
  if [ "${best:-0}" -lt "$min" ]; then echo "too few post-warm-up draws to rescue: $fit (per chain: $d)"; continue; fi
  if [ "${DRY:-0}" = 1 ]; then echo "would rescue: $fit (post-warm-up draws per chain, about: $d)"; n=$((n+1)); continue; fi
  mem=$([ "$frac" = 100 ] && echo 128 || echo 96)
  j=$(sbatch --parsable --export=ALL,FIT="$fit",MODE=rescue,RESCUE_MIN_DRAWS="$min" --job-name=dcm-b4-rescue --comment="$fit" --cpus-per-task=8 --mem=${mem}G --time=12:00:00 \
      --output="$run/logs/rescue_${fit}_%j.log" "$run/tools.slurm")
  echo "rescue: $fit (job $j; post-warm-up draws per chain, about: $d)"; n=$((n+1))
done < "$run/tasks.tsv"
if [ "${DRY:-0}" = 1 ]; then echo "DRY=1: nothing submitted; $n fits would be rescued (run again without DRY=1 to submit)"; exit 0; fi
echo "rescue jobs submitted: $n (each reads the saved draws, writes the fit and its diagnostics, then runs the usual post step)"
echo "Progress: squeue --me -n dcm-b4-rescue (squeue cuts names to 8 characters, so grep rescue finds nothing)"
echo "When done: bash 99_brms4_status.sh; LOO for rescued all-cast fits: bash 109_brms4_loo.sh"
