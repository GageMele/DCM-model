#!/bin/bash
# brms round 4 stationary-AR speed test progress (reads files only; nothing computational on the login node).
# COLLATE=1 also submits the collate job now (compute node) to compare the fits finished so far.
root=/ibex/user/meleg/DCM_MODEL; cd "$root"
run=${RUN:-$(cat logs/latest_brms4_ar_run.txt 2>/dev/null)}; [ -n "$run" ] && [ -d "$run" ] || { echo "no stationary-AR brms4 run found (logs/latest_brms4_ar_run.txt)"; exit 1; }
res=$run/results; echo "run: $run"; date -u
squeue -u "${USER:-$(whoami)}" -o "%.18i %.20j %.9T %.12M %.6C %R" | grep -E "JOBID|dcm-b4s" || echo "(no stationary-AR brms4 jobs in the queue)"
n=$(wc -l < "$run/tasks.tsv"); nf=$(ls "$res"/diag/*_diagnostics.csv 2>/dev/null | wc -l); np=$(ls "$res"/diag/*_peaks.csv 2>/dev/null | wc -l)
echo "fits finished: $nf / $n; post steps finished: $np"
echo; printf "%-20s %-9s %s\n" fit state detail
while IFS=$'\t' read -r grp fit model frac seed iter warmup; do
  log=$run/logs/$fit.log
  if [ -f "$res/diag/${fit}_peaks.csv" ]; then st=done; d=$(grep -h "fitted in\|post done" "$log" 2>/dev/null | sed 's/^[0-9-]* [0-9:]* //' | tr '\n' ' ')
  elif [ -f "$res/diag/${fit}_FAILED.txt" ]; then st=POSTFAIL; d=$(head -c 200 "$res/diag/${fit}_FAILED.txt")
  elif [ -f "$res/diag/${fit}_diagnostics.csv" ]; then st=post; d=$(grep -h "fitted in" "$log" 2>/dev/null | sed 's/^[0-9-]* [0-9:]* //')
  elif [ -f "$log" ]; then
    e=$(grep -hiE "^Error|error in|execution halted|CANCELLED|TIME LIMIT|oom-kill|out of memory" "$log" | tail -2 | tr '\n' ' ')
    if [ -n "$e" ]; then st=FAILED; d=$e; else st=running
      d=$(grep -o "Chain [0-9]* Iteration: *[0-9]* / [0-9]*" "$log" | awk '{c[$2]=$4} END{for(k in c)printf "chain %s %s/%s  ",k,c[k],"'"$iter"'"}')
      [ -n "$d" ] || d=$(tail -1 "$log" | cut -c1-120); fi
  else st=waiting; d=""; fi
  printf "%-20s %-9s %s\n" "$fit" "$st" "$d"
done < "$run/tasks.tsv"
if [ "${COLLATE:-0}" = 1 ]; then echo; echo "=== submitting collate now"; sbatch "$run/collate.slurm"; fi
if [ -f "$res/collate_summary.txt" ]; then echo; echo "=== collate summary ($(date -u -r "$res/collate_summary.txt" +%Y-%m-%dT%H:%MZ))"; cat "$res/collate_summary.txt"
  echo; echo "zip: $res/brms4_summary.zip   (copy: scp <user>@ilogin.ibex.kaust.edu.sa:$res/brms4_summary.zip .)"; fi
