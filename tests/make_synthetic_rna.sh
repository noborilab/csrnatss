#!/bin/bash
# Builds the synthetic RNA-seq tag directory shipped in data/tagdir/condA_rna1
# from the synthetic annotation and csRNA library, deterministically. Read 5'
# ends lie on the RNA strand: along every exon, a few on the other strand,
# some just upstream of csRNA reads (the contamination -rnaRegion looks for)
# and a few at the very start of the chromosome. Usage: make_synthetic_rna.sh
set -euo pipefail
DATA=$(cd "$(dirname "$0")" && pwd)/data
out="$DATA/tagdir/condA_rna1"
mkdir -p "$out"
{
  awk -F'\t' '$3 == "exon" {
    d = $7 == "-" ? 1 : 0
    n = 0
    for (p = $4; p <= $5; p += 15) {
      n++
      print $1 "\t" p "\t" d "\t" (1 + n % 3)
      if (n % 5 == 0) print $1 "\t" p "\t" (1 - d) "\t1"
    }
  }' "$DATA/annotation.gtf"
  awk -F'\t' 'NR % 4 == 0 {
    print $2 "\t" ($4 == 0 ? $3 - 60 : $3 + 60) "\t" $4 "\t2"
  }' "$DATA/tagdir/condA_csrna1/testchr1.tags.tsv"
  printf 'testchr1\t%d\t%d\t3\n' 5 0 40 1 90 0 120 1
} | awk -F'\t' '$2 >= 1' | sort -t $'\t' -k2,2n -k3,3n |
  awk -F'\t' 'BEGIN{OFS="\t"}
    { k = $1 "\t" $2 "\t" $3; if (k == last) { v[n] += $4; next }
      n++; key[n] = k; v[n] = $4; last = k }
    END { for (i = 1; i <= n; i++) print "", key[i], sprintf("%.1f", v[i]), 100 }' \
  > "$out/testchr1.tags.tsv"
pos=$(wc -l < "$out/testchr1.tags.tsv" | tr -d ' ')
tot=$(awk -F'\t' '{s += $5} END{printf "%.1f", s}' "$out/testchr1.tags.tsv")
{
  printf 'name\tUnique Positions\tTotal Tags\n'
  printf 'genome=genome.fa\t%s\t%s\n' "$pos" "$tot"
  printf 'fragmentLengthEstimate=1\t\t\n'
  printf 'peakSizeEstimate=150\t\t\n'
  printf 'gsizeEstimate=79787\t\t\n'
  printf 'testchr1\t%s\t%s\n' "$pos" "$tot"
} > "$out/tagInfo.txt"
