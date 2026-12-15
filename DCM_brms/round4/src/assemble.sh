#!/bin/bash
# Rebuilds brms4.R and 98_brms4.sh from the sources here.
set -e; cd "$(dirname "$0")"
cat p4_head.R p_data.R p4_model.R p_thread.R p4_run.R > brms4.R
m=$(md5sum brms4.R | cut -d' ' -f1)
{ cat p4_install_head.sh brms4.R p4_install_tail.sh; } | sed "s/__MD5__/$m/" > ../98_brms4.sh
echo "brms4.R md5 $m"
