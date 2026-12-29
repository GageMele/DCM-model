#!/bin/bash
# Status of the brms speed test (63_brms_bench.sh): queue, progress of each job, and the timing table.
root=/ibex/user/meleg/DCM_MODEL
cd "$root"
run=$(cat logs/latest_brms_bench_run.txt 2>/dev/null) || { echo "no bench run recorded (logs/latest_brms_bench_run.txt)"; exit 1; }
echo "run: $run"
echo "=== queue"; squeue -u "${USER:-$(whoami)}" -o "%.10i %.22j %.9T %.10M %.6C %R" | grep -E "JOBID|dcm-bench" || echo "(no bench jobs in the queue)"
echo "=== last lines of each log"
for f in "$run"/logs/*.log; do [ -f "$f" ] || continue; echo "--- $(basename "$f")"
  grep -E "Error|error|Iteration|BENCH|fit C|killed|CANCELLED|TIME LIMIT|model name|threaded AR" "$f" | grep -v "^Chain [0-9] Iteration" | tail -4
  grep -E "^Chain [0-9] Iteration" "$f" | tail -4
done
echo "=== timings (seconds per 1000 leapfrog steps per chain: lower is faster)"
source "$run/ibex_environment.sh" >/dev/null 2>&1
Rscript --vanilla - "$run/results/diag" <<'EOF_R'
options(width=250);a<-commandArgs(TRUE);f<-list.files(a[1],"_bench_.*\\.csv$",full.names=TRUE)
if(!length(f)){cat("no finished timings yet\n");quit(save="no")}
b<-do.call(rbind,lapply(f,read.csv));b<-b[order(b$model,b$setup!="plain brms",b$threads_per_chain),]
for(m in unique(b$model)){x<-b[b$model==m,];p<-x$sec_per_1000_leapfrog[x$setup=="plain brms"];p<-if(length(p))p[1] else NA
  t1<-x$sec_per_1000_leapfrog[x$setup=="threaded AR(1)"&x$threads_per_chain==1];t1<-if(length(t1))t1[1] else NA
  x$speedup_vs_plain<-round(p/x$sec_per_1000_leapfrog,2);x$speedup_vs_1thread<-round(t1/x$sec_per_1000_leapfrog,2)
  x$efficiency<-round(x$speedup_vs_1thread/x$threads_per_chain,2)   # 1 = every added thread fully used
  x$cpu_hours_per_1000_leapfrog<-round(x$sec_per_1000_leapfrog*x$cpus/3600,3)
  # full run: 4 chains x 2000 iterations at this run's mean leapfrog steps per draw (a rough guide: warm-up trees are longer)
  x$full_run_days_guess<-round(2000*x$leapfrog_per_chain/(x$iter-x$warmup)*x$sec_per_1000_leapfrog/1000/86400,1)
  print(x[,c("model","setup","threads_per_chain","cpus","rows","sec_per_1000_leapfrog","speedup_vs_plain","speedup_vs_1thread","efficiency",
    "cpu_hours_per_1000_leapfrog","mean_treedepth","warmup_min_mean","sampling_min_mean","wall_min","full_run_days_guess","node","cpu")],row.names=FALSE)
  if(length(unique(x$cpu))>1)cat("NOTE: the jobs ran on different CPU models; compare with care\n")}
EOF_R
echo "=== END"
