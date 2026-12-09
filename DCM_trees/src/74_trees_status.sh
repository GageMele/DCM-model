#!/bin/bash
# Read-only progress of the latest boosted-tree benchmark run (73_trees.sh); prints the combined tables once the
# combine job has finished. PARTIAL=1 combines whatever has finished so far, in a short srun job (not on the login node).
root=/ibex/user/meleg/DCM_MODEL
cd "$root" || exit 1
run=$(cat logs/latest_trees_run.txt) || { echo "no tree benchmark run recorded"; exit 1; }
echo "run: $run"
squeue -u "${USER:-$(whoami)}" -n dcm-trees,dcm-trees-b,dcm-trees-comb -o "%.18i %.14j %.9T %.10M %.6C %R" 2>/dev/null | head -15
sacct -u "${USER:-$(whoami)}" -n -X --name=dcm-trees,dcm-trees-b,dcm-trees-comb -S 2026-12-09 -o JobID%18,JobName%15,State,Elapsed,MaxRSS 2>/dev/null | awk '{print $3}' | sort | uniq -c
nt=$(ls "$run"/results/folds/T*_summary.csv 2>/dev/null | wc -l); nb=$(ls "$run"/results/folds/B_*_summary.csv 2>/dev/null | wc -l)
ne=$(ls "$run"/results/explain_*_importance.csv 2>/dev/null | wc -l)
echo "--- finished: tree CV fits $nt, explanation fits $ne, B refits $nb"
for f in $(grep -l "rror\|FAILED\|Killed\|oom\|CANCELLED" "$run"/tree_*.log "$run"/b_*.log 2>/dev/null); do echo "### $f"; tail -12 "$f"; done
grep -h -A1 "fit_min" "$run"/tree_*.log "$run"/b_*.log 2>/dev/null | grep -v "fit_min\|^--" | awk '{print $1, $2, "fold", $3, "depth", $6, "rounds", $7, "min", $9, "rmse", $10}' | sort | head -70
c=$(ls -t "$run"/combine_*.log 2>/dev/null | head -1)
if [ -n "$c" ] && grep -q "COMBINE DONE" "$c"; then echo "--- combined results"; sed -n '/cross-validation fits finished/,$p' "$c"
elif [ "${PARTIAL:-0}" = 1 ] && [ $((nt+nb)) -gt 0 ]; then echo "--- combined so far (srun, 2 CPUs)"
  srun -p batch -c 2 --mem=32G --time=00:30:00 -J dcm-trees-part bash -c "source $run/ibex_environment.sh >/dev/null 2>&1; MODE=combine OUT_DIR=$run/results DATA_DIR=$(grep -o "DATA_DIR=[^ ]*" $run/run_combine.slurm | head -1 | cut -d= -f2) NTHREADS=2 Rscript --vanilla $run/trees.R" 2>&1 | sed -n '/cross-validation fits finished/,$p'
fi
echo; echo "Audit: $run/audit.log   tables: $run/results/trees_metrics_by_region.csv, trees_cast_dcm.csv   plots: $run/results/plots/"
