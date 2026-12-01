#!/bin/bash
# Builds the small hand-made cases used by run_default.sh, one directory per
# case under <out>, each with csRNA ("cs") and input ("in") tag directories
# on a 20 kb chromosome "c1", and where needed a GTF and a FASTA file.
# Usage: make_fix_cases.sh <out>
set -euo pipefail
out=$1
mkdir -p "$out"

# mktd <dir> <total>: tag directory from "pos strand count [length]" lines on stdin
# (length 30 and the count printed with one decimal unless a length is given),
# plus one read at 19500 because HOMER takes the chromosome's length from
# its last read.
mktd() {
  local d=$1 total=$2
  mkdir -p "$d"
  { cat; echo "19500 + 1"; } |
    awk 'BEGIN{OFS="\t"} {print "", "c1", $1, ($2 == "-" ? 1 : 0), (NF > 3 ? $3 : sprintf("%.1f", $3)), (NF > 3 ? $4 : 30)}' |
    sort -t $'\t' -k3,3n -k4,4n > "$d/c1.tags.tsv"
  local n
  n=$(wc -l < "$d/c1.tags.tsv" | tr -d ' ')
  printf 'name\tUnique Positions\tTotal Tags\ngenome=c1\t%s\t%s\ngsizeEstimate=20000\t\t\nc1\t%s\t%s\n' \
    "$n" "$total" "$n" "$total" > "$d/tagInfo.txt"
}

# A 20 kb random genome, with an LF and a CRLF copy.
awk 'BEGIN{srand(7); print ">c1"; s=""; for (i = 1; i <= 20000; i++) {s = s substr("ACGT", int(rand()*4)+1, 1); if (i % 60 == 0) {print s; s=""}} if (s != "") print s}' \
  > "$out/genome.fa"
awk '{printf "%s\r\n", $0}' "$out/genome.fa" > "$out/genome.crlf.fa"

# ties: two isolated + piles of 4 reads, 150 bp apart, so the two equally
# high candidates mask each other and qsort() decides which one remains.
mkdir -p "$out/ties"
printf '1000 + 4\n1150 + 4\n' | mktd "$out/ties/cs" 1000000

# cobound: G1's first exon gives a true-positive region around 2000, and
# G2's second exon B (2150-2250), centred on the reads at 2000, overlaps it
# once both are resized to 400 bp. G3's long second exon A (1900-6000)
# sorts before B but its resized window lies far to the right, so HOMER's
# scan gives up before reaching B and keeps B as a false positive.
mkdir -p "$out/cobound"
printf '2000 + 20\n' | mktd "$out/cobound/cs" 1000000
printf '2000 + 2\n' | mktd "$out/cobound/in" 1000000
cat > "$out/cobound/genes.gtf" <<'GTF'
c1	t	exon	2000	2100	.	+	.	gene_id "G1"; transcript_id "G1.1";
c1	t	exon	8000	8100	.	+	.	gene_id "G1"; transcript_id "G1.1";
c1	t	exon	1000	1100	.	+	.	gene_id "G2"; transcript_id "G2.1";
c1	t	exon	2150	2250	.	+	.	gene_id "G2"; transcript_id "G2.1";
c1	t	exon	500	600	.	+	.	gene_id "G3"; transcript_id "G3.1";
c1	t	exon	1900	6000	.	+	.	gene_id "G3"; transcript_id "G3.1";
GTF

# rounding: 3 csRNA and 1 input read with 3e6 reads per library, so the
# normalized counts are 10 and 3.33 (and the printed 3.33 rounds).
mkdir -p "$out/rounding"
printf '5000 + 3\n' | mktd "$out/rounding/cs" 3000000
printf '5000 + 1\n' | mktd "$out/rounding/in" 3000000

# negstart: a cluster at 100 whose antisense window starts before the
# chromosome, with antisense reads at 50, and an annotated TSS at 100.
mkdir -p "$out/negstart"
printf '100 + 10\n50 - 5\n' | mktd "$out/negstart/cs" 1000000
printf '100 + 1\n' | mktd "$out/negstart/in" 1000000
cat > "$out/negstart/genes.gtf" <<'GTF'
c1	t	exon	100	600	.	+	.	gene_id "G1"; transcript_id "G1.1";
c1	t	exon	900	1000	.	+	.	gene_id "G1"; transcript_id "G1.1";
GTF

# RNA-seq for negstart: the -rnaRegion window (-50 to 90) starts before the
# chromosome; reads at 30 (in it) and 160 (in the 150 bp window only).
printf '30 + 4\n160 + 6\n' | mktd "$out/negstart/rna" 1000000

# rnaopts: RNA-seq upstream of the cluster at 5000 on its strand and of the
# one at 10000 on the other strand, for -noFilterRNA and -rnaseqStrand.
mkdir -p "$out/rnaopts"
printf '5000 + 10\n10000 + 10\n' | mktd "$out/rnaopts/cs" 1000000
printf '5000 + 1\n10000 + 1\n' | mktd "$out/rnaopts/in" 1000000
printf '4950 + 20\n9950 - 20\n' | mktd "$out/rnaopts/rna" 1000000

# shape: regions for the shape metrics and read features, worked out by
# hand in run_default.sh. A + region (990-1015) with tied maxima at 1000 and
# 1003 and a read below -minScore at 1010; a - region (4985-5005) with tied
# maxima at 4990 and 5000; an empty region; one with two small counts, the
# second of which a bigWig drops (0.05 is not above 0.05).
# Lengths 20-30 and two lengths at 1000 test the length and fragment
# features. cs2 holds a second library for the cross-library maxima. The
# genome is all A but for the bases around the reads.
mkdir -p "$out/shape"
printf '995 + 2 20\n1000 + 5 22\n1000 + 1 30\n1003 + 6 22\n1010 + 0.4 25\n4990 - 8 21\n5000 - 8 23\n9005 + 0.25 22\n9007 + 0.05 22\n' |
  mktd "$out/shape/cs" 1000000
printf '1003 + 10 22\n4990 - 1 21\n' | mktd "$out/shape/cs2" 1000000
printf '1000 + 1\n' | mktd "$out/shape/in" 1000000
printf 'c1\t989\t1015\tR1\t0\t+\nc1\t4984\t5005\tR2\t0\t-\nc1\t7999\t8100\tR3\t0\t+\nc1\t8999\t9010\tR4\t0\t+\n' \
  > "$out/shape/regions.bed"
awk 'BEGIN{
  b[994] = "G"; b[995] = "A"; b[999] = "C"; b[1000] = "G"; b[1002] = "T"; b[1003] = "A";
  b[1010] = "C"; b[4990] = "C"; b[4991] = "A"; b[5000] = "T"; b[5001] = "G";
  print ">c1"; s = ""
  for (i = 1; i <= 20000; i++) { s = s (i in b ? b[i] : "A"); if (i % 60 == 0) { print s; s = "" } }
  if (s != "") print s }' > "$out/shape/genome.fa"

# sequence: valid clusters at 500 and 10000 for the frequency file.
mkdir -p "$out/sequence"
printf '500 + 10\n10000 + 10\n' | mktd "$out/sequence/cs" 1000000
printf '500 + 1\n10000 + 1\n' | mktd "$out/sequence/in" 1000000

# report: no cluster passes the input filter.
mkdir -p "$out/report"
printf '5000 + 10\n' | mktd "$out/report/cs" 1000000
printf '5000 + 10\n' | mktd "$out/report/in" 1000000

# edges: G1.1 and G1.2 share their first exon, so their true-positive
# windows are identical (2925-3075 after centring on the pile at 3000); a
# read at 2925 starts both. G1.1's second exon gives a false positive.
mkdir -p "$out/edges"
printf '3000 + 20\n2925 + 5\n4050 + 8\n' | mktd "$out/edges/cs" 1000000
printf '3000 + 1\n4050 + 4\n' | mktd "$out/edges/in" 1000000
cat > "$out/edges/genes.gtf" <<'GTF'
c1	t	exon	3000	3500	.	+	.	gene_id "G1"; transcript_id "G1.1";
c1	t	exon	4000	4100	.	+	.	gene_id "G1"; transcript_id "G1.1";
c1	t	exon	3000	3500	.	+	.	gene_id "G1"; transcript_id "G1.2";
c1	t	exon	4200	4300	.	+	.	gene_id "G1"; transcript_id "G1.2";
GTF

# genes: the closest TSS is G5.1, whose gene has a biotype; a -Protein
# record of the same gene makes annotatePeaks.pl wipe it.
mkdir -p "$out/genes"
printf '7000 + 10\n' | mktd "$out/genes/cs" 1000000
printf '7000 + 1\n' | mktd "$out/genes/in" 1000000
cat > "$out/genes/genes.gtf" <<'GTF'
c1	t	exon	7000	7500	.	+	.	gene_id "G5"; transcript_id "G5.1"; gene_biotype "protein_coding";
c1	t	CDS	7100	7400	.	+	0	gene_id "G5"; transcript_id "G5.1-Protein";
GTF

# dups: four piles that HOMER centres into two clusters at 1053-1153 with
# -size 100 -minDist 50 -L 0 (findPeaks scores 190 and 160).
mkdir -p "$out/dups"
printf '1025 + 5\n1088 + 3\n1103 + 8\n1164 + 8\n' | mktd "$out/dups/cs" 1000000

# filters: 20 reads on one base without an initiator at 3000 (a spike), the
# same on a YR initiator at 7000, 22-nt reads on YR initiators at
# 11000-11004, and 30-nt reads spread over 15000-15004 without one. The
# genome is all A but for the initiators.
mkdir -p "$out/filters"
printf '3000 + 20\n7000 + 20\n11000 + 7 22\n11002 + 7 22\n11004 + 6 22\n15000 + 5\n15001 + 5\n15002 + 5\n15003 + 5\n15004 + 5\n' |
  mktd "$out/filters/cs" 1000000
printf '3000 + 1\n7000 + 1\n11000 + 1\n15000 + 1\n' | mktd "$out/filters/in" 1000000
awk 'BEGIN{
  b[6999] = "C"; b[10999] = "C"; b[11001] = "C"; b[11003] = "C"
  print ">c1"; s = ""
  for (i = 1; i <= 20000; i++) { s = s (i in b ? b[i] : "A"); if (i % 60 == 0) { print s; s = "" } }
  if (s != "") print s }' > "$out/filters/genome.fa"

# tiers: a strong pile at 5000-5001 and 3 reads at 5070 over one read every
# 100 bp, so that -L 2 removes the cluster at 5070 (its local fold is too
# low) and -L 0 keeps it, overlapping the one at 5000.
mkdir -p "$out/tiers"
{ printf '5000 + 20\n5001 + 20\n5070 + 3\n'
  for p in $(seq 1000 100 9900); do [ "$p" -ge 4900 ] && [ "$p" -le 5200 ] || echo "$p + 1"; done
} | mktd "$out/tiers/cs" 1000000
printf '5000 + 1\n' | mktd "$out/tiers/in" 1000000
