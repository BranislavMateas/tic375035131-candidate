#!/bin/bash
set -e
cd /home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit
export V=/tmp/claude-1000/-home-braniq--t3-scratch-2026-12-09-som-zivotne-presvedceny-ze-dokazes-22d9213e/186e6a24-5754-40e6-b6e5-29aaf8b396bf/scratchpad/venv/bin/python
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
O=../../out/fit
echo "== fit all"; taskset -c 0-5 $V fit2min.py pw_bw03 all null 60000 > /dev/null 2>$O/fit_all.err
echo "== fit S1-69"; taskset -c 0-5 $V fit2min.py pw_bw03 S1-69 null 30000 > /dev/null 2>$O/fit_s169.err
echo "== oos"; taskset -c 0-5 $V oos.py pw_bw03 > $O/oos.log 2>&1
echo "== ffi k"; taskset -c 0-5 $V fitffi_k.py pw_bw03 > $O/fitffi_k.log 2>&1
echo "== figs"; taskset -c 0-5 $V figs.py pw_bw03 > $O/figs.log 2>&1
echo PIPELINE_DONE
