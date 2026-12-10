#!/bin/bash
# usage: ads.sh 'q=...&fl=...&rows=..'   (anonymous ADS token issued by the ADS web UI bootstrap endpoint)
CA=/home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/star/ads_ca.pem
TOKF=/tmp/claude-1000/-home-braniq--t3-scratch-2026-12-10-goal-prepare-a-short-honest-49af0437/3bf64cb4-5e10-42e2-b3cf-c5ed2603329b/scratchpad/ads_token
mkdir -p $(dirname $TOKF)
if [ ! -s $TOKF ] || [ $(( $(date +%s) - $(stat -c %Y $TOKF) )) -gt 1800 ]; then
  curl -s --cacert $CA https://ui.adsabs.harvard.edu/v1/accounts/bootstrap | python3 -c "import sys,json;print(json.load(sys.stdin)['access_token'])" > $TOKF
fi
curl -s --cacert $CA -H "Authorization: Bearer $(cat $TOKF)" "https://api.adsabs.harvard.edu/v1/search/query?$1"
