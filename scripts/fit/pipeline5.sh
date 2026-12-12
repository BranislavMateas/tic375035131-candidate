#!/bin/bash
# Historical batch stage. Use the README commands to reproduce the timing checks.
cd "$(dirname "$0")" || exit 1
export TIC_FIT_OUT="${TIC_FIT_OUT:-$PWD/../../local/fit}"
mkdir -p "$TIC_FIT_OUT" || exit 1
O="$TIC_FIT_OUT"
V="${V:-python3}"
until grep -q PIPELINE4_DONE "$O/pipeline4.log"; do ps -eo args | grep -q "^/bin/bash ./pipeline4.sh" || exit 1; sleep 5; done
OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 "$V" injrec.py 100 24 > "$O/injrec.log" 2>&1
echo INJREC_DONE
