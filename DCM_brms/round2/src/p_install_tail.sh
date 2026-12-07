EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms2.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  brms2.R
SUMS
for m in $models; do
cat > "$run/fit_$m.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-brms2-$m
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=192G
#SBATCH --time=14-00:00:00
#SBATCH --output=$run/logs/${m}_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
export MODEL=$m MODE=\${MODE:-fit}
date -u; hostname
Rscript --vanilla $run/brms2.R
date -u
EOF_SLURM
done
echo; echo "=== check (loads the data, writes the Stan code; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
first=$(echo $models | cut -d' ' -f1)
if ! DRY=1 MODEL=$first Rscript --vanilla "$run/brms2.R"; then echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms2_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
for m in $models; do printf "%-4s " "$m"; sbatch "$run/fit_$m.slurm"; done
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.10i %.20j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-" || true
echo "=== END. Expect several days. Progress: bash 56_brms2_status.sh"
