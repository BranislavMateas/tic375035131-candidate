#!/bin/bash
set -e
# Historical batch stage. Use the README commands to reproduce the timing checks.
cd "$(dirname "$0")" || exit 1
export TIC_FIT_OUT="${TIC_FIT_OUT:-$PWD/../../local/fit}"
mkdir -p "$TIC_FIT_OUT" || exit 1
O="$TIC_FIT_OUT"
V="${V:-python3}"
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
echo "== fit all"; "$V" fit2min.py pw_bw03 all null 60000 > /dev/null 2>"$O/fit_all.err"
echo "== fit S1-69"; "$V" fit2min.py pw_bw03 S1-69 null 30000 > /dev/null 2>"$O/fit_s169.err"
echo "== oos"; "$V" oos.py pw_bw03 > "$O/oos.log" 2>&1
echo "== ffi k"; "$V" fitffi_k.py pw_bw03 > "$O/fitffi_k.log" 2>&1
echo "== figs"; "$V" figs.py pw_bw03 > "$O/figs.log" 2>&1
echo PIPELINE_DONE
