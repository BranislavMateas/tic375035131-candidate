#!/usr/bin/env bash
# Run in this directory. Pass the Python executable and FITS directory.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$PWD/.mpl" NUMBA_CACHE_DIR="$PWD/.numba"
py=$1
data=$2
"$py" windows.py "$data"
for prefix in '' wide_; do
    "$py" fit.py "$data" full "$prefix" &
    first=$!
    "$py" fit.py "$data" grazing "$prefix" &
    second=$!
    "$py" fit.py "$data" binary "$prefix" &
    third=$!
    wait "$first"
    wait "$second"
    wait "$third"
done
"$py" fit.py "$data" inject
"$py" finish.py "$data"
