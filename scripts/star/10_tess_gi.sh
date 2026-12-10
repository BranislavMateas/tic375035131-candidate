#!/bin/bash
# Download the merged TESS GI 2-min (GI_Sxxx.csv) and 20-s (GI_20s_Sxxx.csv) target lists for sectors 1-111 from
# HEASARC and grep for TIC 375035131. Usage: 10_tess_gi.sh <download_dir> <output_txt>
D=$1; OUT=$2; mkdir -p $D; : > $OUT
for s in $(seq -w 1 111); do
  s3=$(printf "%03d" $((10#$s)))
  for kind in GI GI_20s; do
    f=$D/${kind}_S$s3.csv
    [ -s $f ] || curl -sL -m 60 -o $f https://heasarc.gsfc.nasa.gov/docs/tess/data/target_lists/sector${s3}_targets_lists/${kind}_S$s3.csv
    if head -1 $f | grep -q TICID; then
      hit=$(grep -E "^375035131," $f)
      [ -n "$hit" ] && echo "S$s3 $kind: $hit" >> $OUT
    else
      echo "S$s3 $kind: (no list)" >> $OUT.missing
    fi
  done
done
