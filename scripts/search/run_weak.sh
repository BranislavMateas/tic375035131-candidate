#!/bin/bash
set -euo pipefail
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")/../.."
for a in "199547573 2.643437 2393.2467 1.4 qlp" "382098683 4.351693 2251.6987 2.1 qlp" "382098683 4.351693 2251.6987 2.1 ffi"; do
  set -- $a
  echo "=== $a  $(date +%T)"
  python scripts/search/weak.py "$@" "${TIC_SEARCH_OUT:-local/search}/weak" 150
done
echo ALLDONE $(date +%T)
