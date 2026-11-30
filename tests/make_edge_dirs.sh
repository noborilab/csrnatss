#!/bin/bash
# Build small tag directories that exercise code paths the real libraries do
# not reach. Usage: make_edge_dirs.sh <source tag directory> <output dir>
#
# The source should be a HOMER tag directory with chromosomes named 1..5,
# Mt and Pt (the Arabidopsis libraries used by run.sh). Everything is derived
# deterministically from it with awk.
#
#   unsorted    Mt and Pt with their lines shuffled and some records split in
#               two, so ChrTags::optimizeTags has to sort and merge
#   pairedend   sorted Mt and Pt but pairedEnd=true in tagInfo.txt, which
#               forces the sort-and-merge path even for sorted files
#   fractional  Mt and Pt with non-dyadic weights (0.3, 0.7, 1.1, ...), so
#               float summation order matters
#   chrnames    the first 2 Mb of chromosomes 1-5 renamed to chr1, chr2,
#               chr10, chrX and scaffold_7, plus chrM, to test chrcmp order
#   nogsize     sorted Mt and Pt with no gsizeEstimate in tagInfo.txt, so
#               the default genome size of 2e9 applies
#   longreads   Mt with read lengths beyond 127, unsorted, so cmpTags compares
#               lengths truncated to char
set -euo pipefail
src=$1
out=$2
mkdir -p "$out"

write_info() {  # write_info <dir> [extra tagInfo line]
  local d=$1 extra=${2:-}
  local tot pos
  tot=$(cat "$d"/*.tags.tsv | awk -F'\t' '{s+=$5} END{printf "%.1f", s}')
  pos=$(cat "$d"/*.tags.tsv | wc -l | tr -d ' ')
  {
    printf 'name\tUnique Positions\tTotal Tags\n'
    printf 'genome=edge\t%s\t%s\n' "$pos" "$tot"
    printf 'fragmentLengthEstimate=150\t\t\n'
    printf 'peakSizeEstimate=150\t\t\n'
    [ "${GSIZE:-}" != none ] && printf 'gsizeEstimate=%s\t\t\n' "${GSIZE:-119639655}"
    [ -n "$extra" ] && printf '%s\t\t\n' "$extra"
    for f in "$d"/*.tags.tsv; do
      c=$(basename "$f" .tags.tsv)
      awk -F'\t' -v c="$c" '{s+=$5; n++} END{printf "%s\t%d\t%.1f\n", c, n, s}' "$f"
    done
  } > "$d/tagInfo.txt"
}

shuffle() {  # deterministic shuffle on stdin
  awk -v seed="$1" 'BEGIN{srand(seed)} {printf "%.10f\t%s\n", rand(), $0}' |
    sort -k1,1 | cut -f2-
}

# unsorted: split every fifth record with weight >= 2 into two records
mkdir -p "$out/unsorted"
for c in Mt Pt; do
  awk -F'\t' 'BEGIN{OFS="\t"} NR%5==0 && $5>=2 {w=$5; $5=sprintf("%.1f", 1); print; $5=sprintf("%.1f", w-1); print; next} {print}' \
    "$src/$c.tags.tsv" | shuffle 7 > "$out/unsorted/$c.tags.tsv"
done
write_info "$out/unsorted"

mkdir -p "$out/pairedend"
for c in Mt Pt; do
  awk -F'\t' 'BEGIN{OFS="\t"} NR%7==0 {w=$5; $5="1.0"; print; $5=sprintf("%.1f", w); print; next} {print}' \
    "$src/$c.tags.tsv" > "$out/pairedend/$c.tags.tsv"
done
write_info "$out/pairedend" "pairedEnd=true"

mkdir -p "$out/fractional"
for c in Mt Pt; do
  awk -F'\t' 'BEGIN{OFS="\t"; split("0.3 0.7 1.1 0.1 2.3 0.9", w, " ")} {$5=sprintf("%.1f", $5*w[NR%6+1]); if ($5+0==0) $5="0.1"; print}' \
    "$src/$c.tags.tsv" > "$out/fractional/$c.tags.tsv"
done
write_info "$out/fractional"

mkdir -p "$out/chrnames"
i=0
for pair in 1:chr1 2:chr10 3:chr2 4:chrX 5:scaffold_7 Mt:chrM; do
  c=${pair%%:*}; n=${pair#*:}
  awk -F'\t' -v n="$n" 'BEGIN{OFS="\t"} $3<=2000000 {$2=n; print}' "$src/$c.tags.tsv" \
    > "$out/chrnames/$n.tags.tsv"
done
GSIZE=10000000 write_info "$out/chrnames"

mkdir -p "$out/longreads"
awk -F'\t' 'BEGIN{OFS="\t"} {split("20 130 150 258 300 386", L, " "); $6=L[NR%6+1]; print} NR%3==0 {$6=L[(NR+3)%6+1]; print}' \
  "$src/Mt.tags.tsv" | shuffle 11 > "$out/longreads/Mt.tags.tsv"
write_info "$out/longreads"

mkdir -p "$out/nogsize"
cp "$src/Mt.tags.tsv" "$src/Pt.tags.tsv" "$out/nogsize/"
GSIZE=none write_info "$out/nogsize"
