#!/bin/bash
# Rebuilds brms2.R and 77_brms3.sh from the sources here.
set -e; cd "$(dirname "$0")"
cat p_head.R p_data.R p_model.R p_thread.R p_run.R > brms2.R
m=$(md5sum brms2.R | cut -d' ' -f1)
{ cat p_install_head.sh brms2.R p_install_tail.sh; } | sed "s/__MD5__/$m/" > ../77_brms3.sh
echo "brms2.R md5 $m"
