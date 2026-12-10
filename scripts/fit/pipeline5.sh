#!/bin/bash
cd /home/braniq/.t3/scratch/2026-12-10-goal-prepare-a-short-honest-49af0437/analysis/scripts/fit
O=../../out/fit
until grep -q PIPELINE4_DONE $O/pipeline4.log; do ps -eo args | grep -q "^/bin/bash ./pipeline4.sh" || exit 1; sleep 5; done
OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 taskset -c 0-5 /tmp/claude-1000/-home-braniq--t3-scratch-2026-12-09-som-zivotne-presvedceny-ze-dokazes-22d9213e/186e6a24-5754-40e6-b6e5-29aaf8b396bf/scratchpad/venv/bin/python injrec.py 100 24 > $O/injrec.log 2>&1
echo INJREC_DONE
