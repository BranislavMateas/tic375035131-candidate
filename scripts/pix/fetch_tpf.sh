#!/bin/bash
# Download TESS-SPOC FFI target pixel files (HLSP tess-spoc) for TIC 375035131, sectors from data/sectors_ffi.csv
OUT=$1; tt=0000000375035131
secs="1 2 3 4 5 6 7 8 9 10 11 12 13 27 29 30 31 32 33 34 35 36 37 39 62 63 64 65 66 67 68 69"
for s in $secs; do
  ss=$(printf %04d $s); f=hlsp_tess-spoc_tess_phot_${tt}-s${ss}_tess_v1_tp.fits
  [ -s $OUT/$f ] && continue
  curl -sf -o $OUT/$f "https://stpubdata.s3.amazonaws.com/mast/hlsp/tess-spoc/s${ss}/target/${tt:0:4}/${tt:4:4}/${tt:8:4}/${tt:12:4}/$f" || \
  curl -sf -o $OUT/$f "https://archive.stsci.edu/hlsps/tess-spoc/s${ss}/target/${tt:0:4}/${tt:4:4}/${tt:8:4}/${tt:12:4}/$f" || echo "FAIL $s"
done
echo DONE
