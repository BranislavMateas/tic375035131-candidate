#!/bin/bash
set -e
# Historical batch stage. Use the README commands to reproduce the timing checks.
cd "$(dirname "$0")" || exit 1
export TIC_FIT_OUT="${TIC_FIT_OUT:-$PWD/../../local/fit}"
mkdir -p "$TIC_FIT_OUT" || exit 1
O="$TIC_FIT_OUT"
V="${V:-python3}"
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
until grep -q "PIPELINE_DONE" "$O/pipeline2.log" || ! pgrep -f pipeline2.sh >/dev/null; do sleep 5; done
grep -q "PIPELINE_DONE" "$O/pipeline2.log" || { echo "pipeline2 failed"; exit 1; }
for f in fit_2min_pw_bw03_all_null.json fit_2min_pw_bw03_all_null.log post_2min_pw_bw03_all_null.npz fit_ffi_k_pw_bw03.json; do cp "$O/$f" "$O/quick_$f"; done
echo "== fit all strict"; "$V" fit2min.py pw_bw03 all null 40000 strict > /dev/null 2>"$O/fit_all.err"
echo "== ffi k"; "$V" fitffi_k.py pw_bw03 > "$O/fitffi_k.log" 2>&1
echo "== figs"; "$V" figs.py pw_bw03 > "$O/figs.log" 2>&1
echo PIPELINE3_DONE
