#!/bin/bash
# Pass a URL-encoded query as the sole argument, e.g. 'q=...&fl=...&rows=...'.
set -euo pipefail
: "${ADS_TOKEN:?Set ADS_TOKEN to your NASA ADS API token}"
curl --fail --silent --show-error --header @- \
    "https://api.adsabs.harvard.edu/v1/search/query?${1:?Missing query}" \
    <<< "Authorization: Bearer $ADS_TOKEN"
