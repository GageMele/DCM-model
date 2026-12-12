EOF_R
(cd "$run" && md5sum -c --quiet) <<SUMS || { echo "embedded brms2.R corrupted (bad download/upload?); nothing submitted"; exit 1; }
__MD5__  brms2.R
SUMS
jobs=()
for m in $models; do for s in $setups; do
  case $s in plain) th=0; cpus=4;; t[0-9]*) th=${s#t}; cpus=$((4*th));; *) echo "unknown setup $s (plain or tN)"; exit 1;; esac
  cat > "$run/bench_${m}_$s.slurm" <<EOF_SLURM
#!/bin/bash
#SBATCH --job-name=dcm-bench-$m-$s
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=$cpus
#SBATCH --mem=64G
#SBATCH --time=3-00:00:00
#SBATCH --output=$run/logs/${m}_${s}_%j.log
source $run/ibex_environment.sh
source $run/settings.sh
export MODEL=$m MODE=fit THREADS=$th TAG=_$s
date -u; hostname; grep -m1 "model name" /proc/cpuinfo || true
Rscript --vanilla $run/brms2.R
date -u
EOF_SLURM
  jobs+=("$run/bench_${m}_$s.slurm")
done; done
echo; echo "=== check (loads the data, writes the Stan code, incl. the threaded AR(1) code; nothing is fitted)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
source "$run/settings.sh"
first=$(echo $models | cut -d' ' -f1)
if ! DRY=1 MODEL=$first Rscript --vanilla "$run/brms2.R"; then echo "CHECK FAILED: nothing submitted. Paste this output to Claude."; exit 3; fi
echo "$run" > logs/latest_brms_bench_run.txt
[ "${DRY_ONLY:-0}" = 1 ] && { echo "DRY_ONLY=1: nothing submitted"; exit 0; }
echo; echo "=== submitting"
for j in "${jobs[@]}"; do printf "%-22s " "$(basename "$j" .slurm)"; sbatch "$j"; done
sleep 3; squeue -u "${USER:-$(whoami)}" -o "%.10i %.22j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-" || true
echo "=== END. The 40-CPU jobs should finish within hours, plain brms may take a day. Progress: bash 64_brms_bench_status.sh"
