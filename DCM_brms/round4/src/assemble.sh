#!/bin/bash
# Rebuilds brms4.R and the installers from the sources here. 98_brms4.sh (1 m, run 15 Dec with brms4.R md5
# d555b29abc191b5d28ee6e0d3b2ec397, repo commit ea4fe0a) is left as run; this builds the binned copy.
set -e; cd "$(dirname "$0")"
cat p4_head.R p_data.R p4_model.R p_thread.R p4_run.R > brms4.R
m=$(md5sum brms4.R | cut -d' ' -f1)
{ cat p4b_install_head.sh brms4.R p4b_install_tail.sh; } | sed "s/__MD5__/$m/" > ../100_brms4_bins.sh
sed -e 's#logs/latest_brms4_run.txt#logs/latest_brms4_bins_run.txt#g' -e 's#brms round 4 progress#brms round 4 binned-copy progress#' -e 's#no brms4 run found#no binned brms4 run found#' \
  -e 's#dcm-b4|#dcm-b4b|#;s#"JOBID|dcm-b4"#"JOBID|dcm-b4b"#' -e 's#(no brms4 jobs#(no binned brms4 jobs#' ../99_brms4_status.sh > ../101_brms4_bins_status.sh
{ cat p4fix_head.sh brms4.R p4fix_tail.sh; } | sed "s/__MD5__/$m/g" > ../104_brms4_postfix.sh
{ cat p4s_install_head.sh brms4.R p4s_install_tail.sh; } | sed "s/__MD5__/$m/" > ../105_brms4_arstat.sh
sed -e 's#logs/latest_brms4_run.txt#logs/latest_brms4_ar_run.txt#g' -e 's#brms round 4 progress#brms round 4 stationary-AR speed test progress#' -e 's#no brms4 run found#no stationary-AR brms4 run found#' \
  -e 's#dcm-b4|#dcm-b4s|#;s#"JOBID|dcm-b4"#"JOBID|dcm-b4s"#' -e 's#(no brms4 jobs#(no stationary-AR brms4 jobs#' ../99_brms4_status.sh > ../106_brms4_arstat_status.sh
{ cat p4f_install_head.sh brms4.R p4f_install_tail.sh; } | sed "s/__MD5__/$m/" > ../107_brms4_final.sh
sed -e 's#logs/latest_brms4_run.txt#logs/latest_brms4_final_run.txt#g' -e 's#brms round 4 progress#brms round 4 final-candidate progress#' -e 's#no brms4 run found#no final brms4 run found#' \
  -e 's#dcm-b4|#dcm-b4f|#;s#"JOBID|dcm-b4"#"JOBID|dcm-b4f"#' -e 's#(no brms4 jobs#(no final brms4 jobs#' ../99_brms4_status.sh > ../108_brms4_final_status.sh
{ sed 's#__TITLE__#109_brms4_loo.sh (21 Dec 2026): leave-one-cast-out PSIS-LOO for the finished 1 m brms fits (default: all-cast fits).#' p4t_head.sh; cat brms4.R p4t_mid.sh p4t_loo_tail.sh; } | sed "s/__MD5__/$m/" > ../109_brms4_loo.sh
{ sed 's#__TITLE__#110_brms4_rescue.sh (21 Dec 2026): rescues 1 m brms fits stopped by the 14-day limit after warm-up (post-warm-up draws already on disk), then runs post. DRY=1 lists only; FITS="..." limits it; RESCUE_MIN_DRAWS (50).#' p4t_head.sh; cat brms4.R p4t_mid.sh p4t_rescue_tail.sh; } | sed "s/__MD5__/$m/" > ../110_brms4_rescue.sh
echo "brms4.R md5 $m"
