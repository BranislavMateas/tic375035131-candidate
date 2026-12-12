#!/bin/bash
# Historical batch stage. Use the README commands to reproduce the timing checks.
cd "$(dirname "$0")" || exit 1
export TIC_FIT_OUT="${TIC_FIT_OUT:-$PWD/../../local/fit}"
mkdir -p "$TIC_FIT_OUT" || exit 1
O="$TIC_FIT_OUT"
V="${V:-python3}"
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while ps -eo args | grep -q "^/bin/bash ./pipeline4.sh"; do sleep 5; done
set -e
echo "== fit all nongrazing"; "$V" fit2min.py pw_bw03 all null 24000 strict nongrazing > /dev/null 2>"$O/fit_all_ng.err"
echo "== ffi k"; "$V" fitffi_k.py pw_bw03 > "$O/fitffi_k.log" 2>&1
echo "== figs"; "$V" figs.py pw_bw03 > "$O/figs.log" 2>&1
echo "== injrec"; "$V" injrec.py 66 18 > "$O/injrec.log" 2>&1
echo PIPELINE6_DONE
