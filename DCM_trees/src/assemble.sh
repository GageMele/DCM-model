#!/bin/bash
# Build trees.R and the installer 73_trees.sh (one folder up) from the parts in src/:
#   trees.R     = t_head.R + verbatim blocks of round 17 r17.R (data prep, B fit / scoring code, pool and folds)
#                 + t_main.R (tree covariates, xgboost fits, B refit, audit) + t_combine.R (tables and plots)
#   73_trees.sh = 73_trees.in.sh with trees.R embedded (heredoc) and its md5, as the earlier installers.
#   ablate.R    = trees.R + t_ablate.R;  75_trees_ablation.sh = 75_trees_ablation.in.sh with ablate.R embedded.
# Usage: R17=/path/to/r17.R bash src/assemble.sh   (r17.R must be the round 17 version, md5 781a300d...)
set -euo pipefail
cd "$(dirname "$0")"; R17=${R17:-../../DCM_mgcv/round17/r17.R}   # repo layout; in the Ibex project-files layout use ../../mgcv_round17/r17.R
[ "$(md5sum < "$R17" | cut -d' ' -f1)" = 781a300dc48561a00a0c1522593269c4 ] || { echo "r17.R is not the round 17 version"; exit 1; }
{
cat t_head.R
echo "# ---------------------------------------------------------------- copied verbatim from r17.R (md5 781a300dc48561a00a0c1522593269c4), lines 16-513"
sed -n 16,513p "$R17"
echo "have_gg<-requireNamespace(\"ggplot2\",quietly=TRUE)   # as r17.R line 524"
echo "# ---------------------------------------------------------------- copied verbatim from r17.R, lines 594-604 and 606-620 (pool and folds)"
echo 'MODE<-env("MODE","audit")'
echo 'CV_POOL<-env("CV_POOL","primary_p100_all");K<-as.integer(env("CV_K","5"))   # as r17.R line 589'
echo 'FIXED<-c("primary_p75_frozen","primary_validation","primary_reserve");SEED<-c(date=1001,cruise=2001)   # as r17.R lines 590-591'
sed -n 594,604p "$R17"
echo '# as r17.R line 605, but the combine step needs no data, so it skips reading the raw CTD file'
echo 'tt<-if(MODE=="combine")NULL else env_table(CTD_INPUT);if(MODE!="combine"&&is.null(tt))stop("needs the raw CTD csv: set CTD_INPUT")'
sed -n 606,620p "$R17"
cat t_main.R t_combine.R
} > ../trees.R
m=$(md5sum ../trees.R | cut -d' ' -f1)
python3 - "$m" <<'PY'
import sys
m=sys.argv[1]; t=open('73_trees.in.sh').read(); r=open('../trees.R').read().rstrip('\n')
assert 'EOF_R' not in r
open('../73_trees.sh','w').write(t.replace('__TREES_R__',r).replace('__MD5__',m))
PY
# ablate.R = trees.R unchanged + the drop-one / add-one code; 75_trees_ablation.sh embeds it
cat ../trees.R t_ablate.R > ../ablate.R
ma=$(md5sum ../ablate.R | cut -d' ' -f1)
python3 - "$ma" <<'PY'
import sys
m=sys.argv[1]; t=open('75_trees_ablation.in.sh').read(); r=open('../ablate.R').read().rstrip('\n')
assert 'EOF_R' not in r
open('../75_trees_ablation.sh','w').write(t.replace('__ABLATE_R__',r).replace('__MD5__',m))
PY
cp 74_trees_status.sh 76_trees_ablation_status.sh ../; chmod +x ../73_trees.sh ../74_trees_status.sh ../75_trees_ablation.sh ../76_trees_ablation_status.sh
for f in ../7[3-6]_*.sh; do bash -n "$f"; done
Rscript -e 'invisible(parse("../ablate.R"))'
echo "trees.R md5 $m   ablate.R md5 $ma"
