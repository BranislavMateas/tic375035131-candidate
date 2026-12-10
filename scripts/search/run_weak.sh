#!/bin/bash
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis
for a in "199547573 2.643437 2393.2467 1.4 qlp" "382098683 4.351693 2251.6987 2.1 qlp" "382098683 4.351693 2251.6987 2.1 ffi"; do
  set -- $a
  echo "=== $a  $(date +%T)"
  taskset -c 11 /tmp/claude-1000/-home-braniq--t3-scratch-2026-12-09-som-zivotne-presvedceny-ze-dokazes-22d9213e/186e6a24-5754-40e6-b6e5-29aaf8b396bf/scratchpad/venv/bin/python scripts/search/weak.py $1 $2 $3 $4 $5 out/search/weak 150
done
echo ALLDONE $(date +%T)
