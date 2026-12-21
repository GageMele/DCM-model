EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { rm -f "$run/brms4_tools.R.new"; echo "embedded brms4.R corrupted (bad download?); nothing changed"; exit 1; }
__MD5__  brms4_tools.R.new
SUMS
mv -f "$run/brms4_tools.R.new" "$run/brms4_tools.R"
# one job per fit; FIT and MODE come from sbatch --export; threads as in the fit's group (for the diagnostics table)
cat > "$run/tools.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
source $run/ibex_environment.sh
source $run/settings.sh
IFS=\$'\t' read -r grp fit model frac seed iter warmup < <(grep -P "^[^\t]*\t\${FIT}\t" $run/tasks.tsv)
case \$frac in 100) t=8;; 75) t=6;; 50) t=4;; *) t=2;; esac
export MODEL=\$model FIT_ID=\$fit FRAC=\$frac SEED=\$seed ITER=\$iter WARMUP=\$warmup THREADS=\$t
date -u; hostname; echo "MODE=\$MODE fit \$fit (\$model, \$frac% of casts, subset \$seed)"
Rscript --vanilla $run/brms4_tools.R
date -u
EOF_SLURM
queued() { squeue -h -u "${USER:-$(whoami)}" -n "$1" -o "%k" 2>/dev/null | grep -qx "$2"; }
