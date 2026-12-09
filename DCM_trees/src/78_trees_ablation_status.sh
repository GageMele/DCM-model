#!/bin/bash
# Read-only progress of the latest drop-one / add-one run (77_trees_ablation.sh); prints the combined tables once the
# combine job has finished. PARTIAL=1 combines whatever has finished so far, in a short srun job (not on the login node).
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_trees_ablate_run.txt) || { echo "no ablation run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-trees-ab,dcm-trees-abc -o "%.18i %.14j %.9T %.10M %.6C %R" 2>/dev/null | head -8
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-trees-ab,dcm-trees-abc -S 2026-12-09 -o State 2>/dev/null | sort | uniq -c
n=$(ls "$run"/results/folds/ab*_summary.csv 2>/dev/null | wc -l); echo "--- fits finished: $n of 200"
for f in $(grep -l "rror\|Killed\|oom\|CANCELLED" "$run"/ab_*.log 2>/dev/null | head -5); do echo "### $f"; tail -12 "$f"; done
c=$(ls -t "$run"/ablate_combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "ABLATE COMBINE DONE" "$c"; then echo "--- combined results"; sed -n '/fits finished/,$p' "$c"
elif [ "${PARTIAL:-0}" = 1 ] && [ "$n" -gt 0 ]; then echo "--- combined so far (srun, 2 CPUs)"
  srun -p batch -c 2 --mem=32G --time=00:30:00 -J dcm-trees-part bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; $(grep -o 'export DATA_DIR=.*' $run/run_ablate_combine.slurm | head -1); Rscript --vanilla $run/ablate.R" 2>&1 | sed -n '/fits finished/,$p'
fi
echo; echo "Table: $run/results/ablation_results.csv"
