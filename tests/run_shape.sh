#!/bin/bash
# Compares `csrnatss shape` with the thick BED files that the csRNA-seq
# pipeline's annotation (tssUtils on the pipeline's bigWigs) wrote for a
# project. CSRNATSS_TEST_SHAPE names the project's results directory, with
# tagdir/, tss.final.bed, norm_factors.txt, tss.final.cpm.txt, bed_thick/
# and tss.final.filt.thick_{max,median}[.size1].bed. Skipped when unset.
set -uo pipefail
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
[ -f "$SCRIPT_DIR/local.env" ] && . "$SCRIPT_DIR/local.env"
CSRNATSS=${CSRNATSS:-"$SCRIPT_DIR/../csrnatss"}
R=${CSRNATSS_TEST_SHAPE:-}
OUT=${CSRNATSS_TEST_OUT:-"$SCRIPT_DIR/_out"}/shape
if [ -z "$R" ] || [ ! -f "$R/tss.final.bed" ]; then
  echo "Skipping the thick BED comparison: CSRNATSS_TEST_SHAPE not set"
  exit 0
fi
rm -rf "$OUT"
mkdir -p "$OUT"
samples=$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == "sample") c = i; next} {print $c}' \
  "$R/norm_factors.txt")
dirs=""
for s in $samples; do dirs="$dirs $R/tagdir/$s"; done
# shellcheck disable=SC2086
"$CSRNATSS" shape $dirs -regions "$R/tss.final.bed" -normFactors "$R/norm_factors.txt" \
  -cpm "$R/tss.final.cpm.txt" -thick q1_q9,q2_q8,q5,max,median -cpu 4 -o "$OUT/tss" 2> "$OUT/log" ||
  { echo "csrnatss shape failed"; exit 1; }
n=0
bad=0
for s in $samples; do
  for t in q1_q9 q2_q8 q5; do
    n=$((n + 1))
    cmp -s "$R/bed_thick/$s.tss.thick_$t.bed" "$OUT/tss.$s.thick_$t.bed" ||
      { bad=$((bad + 1)); echo "  differs: $s thick_$t"; }
  done
done
for t in max max.size1 median median.size1; do
  n=$((n + 1))
  cmp -s "$R/tss.final.filt.thick_$t.bed" "$OUT/tss.thick_$t.bed" ||
    { bad=$((bad + 1)); echo "  differs: thick_$t"; }
done
echo "Thick BED files identical to the pipeline's: $((n - bad)) of $n"
[ "$bad" -eq 0 ]
