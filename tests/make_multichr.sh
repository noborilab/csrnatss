#!/bin/bash
# Builds a small multi-chromosome case from the synthetic data in
# tests/data, so that -cpu has several chromosomes to work on (the shipped
# synthetic genome has one). Usage: make_multichr.sh <out>
#
# Writes <out>/multi_cs, <out>/multi_in and <out>/multi_rna (tag directories),
# <out>/multi_genome.fa and <out>/multi_genes.gtf, with
#   testchr1    condA_csrna1 and condA_input1 as they are
#   chr2        condA_csrna2 and condA_input2
#   chr10       condB_csrna1, and every other condA_input1 record
#   scaffold_3  condA_csrna1 shifted by 1 kb, csRNA only and not in the FASTA
#   chrM        every third condA_input1 record, input only
# and RNA-seq from condA_rna1 on testchr1, every other record of it on chr2
# and the records past 30 kb on chr10.
# chr2 and chr10 copy testchr1's sequence and genes (with the chromosome
# name prefixed to the IDs), and the FASTA and GTF each add a chromosome no
# library has.
set -euo pipefail
DATA=$(cd "$(dirname "$0")" && pwd)/data
SYN="$DATA/tagdir"
out=$1
mkdir -p "$out/multi_cs" "$out/multi_in" "$out/multi_rna"

rename() {  # rename <chr> [awk condition] [shift]: tag records on stdin
  awk -F'\t' -v c="$1" -v s="${3:-0}" 'BEGIN{OFS="\t"} '"${2:-1}"' {$2 = c; $3 += s; print}'
}
rename testchr1 < "$SYN/condA_csrna1/testchr1.tags.tsv" > "$out/multi_cs/testchr1.tags.tsv"
rename chr2 < "$SYN/condA_csrna2/testchr1.tags.tsv" > "$out/multi_cs/chr2.tags.tsv"
rename chr10 < "$SYN/condB_csrna1/testchr1.tags.tsv" > "$out/multi_cs/chr10.tags.tsv"
rename scaffold_3 1 1000 < "$SYN/condA_csrna1/testchr1.tags.tsv" > "$out/multi_cs/scaffold_3.tags.tsv"
rename testchr1 < "$SYN/condA_input1/testchr1.tags.tsv" > "$out/multi_in/testchr1.tags.tsv"
rename chr2 < "$SYN/condA_input2/testchr1.tags.tsv" > "$out/multi_in/chr2.tags.tsv"
rename chr10 'NR % 2 == 0' < "$SYN/condA_input1/testchr1.tags.tsv" > "$out/multi_in/chr10.tags.tsv"
rename chrM 'NR % 3 == 0' < "$SYN/condA_input1/testchr1.tags.tsv" > "$out/multi_in/chrM.tags.tsv"
rename testchr1 < "$SYN/condA_rna1/testchr1.tags.tsv" > "$out/multi_rna/testchr1.tags.tsv"
rename chr2 'NR % 2 == 0' < "$SYN/condA_rna1/testchr1.tags.tsv" > "$out/multi_rna/chr2.tags.tsv"
rename chr10 '$3 > 30000' < "$SYN/condA_rna1/testchr1.tags.tsv" > "$out/multi_rna/chr10.tags.tsv"

for d in "$out/multi_cs" "$out/multi_in" "$out/multi_rna"; do
  tot=$(cat "$d"/*.tags.tsv | awk -F'\t' '{s += $5} END{printf "%.1f", s}')
  pos=$(cat "$d"/*.tags.tsv | wc -l | tr -d ' ')
  {
    printf 'name\tUnique Positions\tTotal Tags\n'
    printf 'genome=multi\t%s\t%s\n' "$pos" "$tot"
    printf 'fragmentLengthEstimate=150\t\t\n'
    printf 'peakSizeEstimate=150\t\t\n'
    printf 'gsizeEstimate=320000\t\t\n'
    for f in "$d"/*.tags.tsv; do
      awk -F'\t' -v c="$(basename "$f" .tags.tsv)" \
        '{s += $5; n++} END{printf "%s\t%d\t%.1f\n", c, n, s}' "$f"
    done
  } > "$d/tagInfo.txt"
done

for c in testchr1 chr2 chr10 unplaced; do
  sed "1s/.*/>$c/" "$DATA/genome.fa"
done > "$out/multi_genome.fa"
for c in testchr1 chr2 chr10 gtfonly; do
  awk -F'\t' -v c="$c" 'BEGIN{OFS="\t"} {$1 = c; gsub(/ "/, " \"" c "_", $9); print}' \
    "$DATA/annotation.gtf"
done > "$out/multi_genes.gtf"
