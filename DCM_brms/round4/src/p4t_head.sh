#!/bin/bash
# __TITLE__
# Uses a separate copy of the current brms4.R in the 1 m run folder (brms4_tools.R, MODE=loo / rescue / collate);
# the running fits keep their own brms4.R untouched. Login node: file copies, squeue and sbatch only; every R step
# runs on a compute node.
set -euo pipefail
root=/ibex/user/meleg/DCM_MODEL; cd "$root"
run=${RUN:-$(cat logs/latest_brms4_run.txt 2>/dev/null || true)}
[ -n "$run" ] && [ -f "$run/tasks.tsv" ] || { echo "1 m brms4 run not found (logs/latest_brms4_run.txt; set RUN)"; exit 1; }
echo "1 m run: $run"
cat > "$run/brms4_tools.R.new" <<'EOF_R'
