#!/bin/bash
# Cone search (5") around TIC 375035131 in literature catalogues via the VizieR mirror at CfA (CDS Strasbourg was down).
OUT=$1; mkdir -p $OUT
for cat in J/MNRAS/511/6179 J/AJ/158/122 J/AJ/168/159 J/AJ/159/60 J/AJ/161/233 J/A+A/689/A288 J/ApJS/287/8; do
  f=$OUT/$(echo $cat | tr '/+' '__').tsv
  curl -s -m 120 "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=$cat&-c=99.647286%20-62.560481&-c.rs=5&-out.all&-out.max=50" -o $f
  echo "=== $cat: $(grep -m1 '^#Title' $f)"
  awk '/^#Table/{t=$2} /^#/ {next} NF>0 {print t"\t"$0}' $f | grep -v -E "^\S+\s+-+(\s|-)*$" | head -20
done
