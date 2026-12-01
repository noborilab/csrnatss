#!/bin/bash
# Tests of default mode that need no HOMER: each HOMER bug csrnatss fixes is
# shown on a small hand-made case (make_fix_cases.sh), with HOMER's
# behaviour under -homerCompat and the fixed one by default; and default
# output is checked to be deterministic, independent of the order of tag
# records and GTF lines, and independent of the C library's qsort() (by
# building csrnatss with a different sort, altsort.c) and of the number of
# threads (-cpu), also on a multi-chromosome case (make_multichr.sh).
#
#   CSRNATSS_TEST_OUT   scratch directory (default tests/_out)
#   CC                  compiler for the alternative-sort build (default cc)
set -uo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
CSRNATSS=${CSRNATSS:-"$SCRIPT_DIR/../csrnatss"}
OUT=${CSRNATSS_TEST_OUT:-"$SCRIPT_DIR/_out"}/default
DATA="$SCRIPT_DIR/data"
CC=${CC:-cc}

if [ ! -x "$CSRNATSS" ]; then
  echo "csrnatss binary not found at $CSRNATSS; run make first." >&2
  exit 2
fi
rm -rf "$OUT"
mkdir -p "$OUT"
F="$OUT/cases"
bash "$SCRIPT_DIR/make_fix_cases.sh" "$F"

npass=0
nfail=0
check() {  # check <description> <command...>
  local what=$1; shift
  if "$@" > /dev/null 2>&1; then
    npass=$((npass + 1))
    echo "  ok    $what"
  else
    nfail=$((nfail + 1))
    echo "  FAIL  $what"
  fi
}

ARGS="-size 100 -ntagThreshold 3 -pseudoCount 1 -defaultLog2Fold 1 -L 0"
# call_case <case> <mode: compat|default> [extra args]: runs csrnatss call
# on a case into $F/<case>/<mode>; the exit status goes to exit.txt.
call_case() {
  local c=$1 m=$2; shift 2
  local d="$F/$c/$m" opt="" g=""
  [ "$m" = compat ] && opt=-homerCompat
  [ -f "$F/$c/genes.gtf" ] && g="-gtf $F/$c/genes.gtf"
  mkdir -p "$d"
  # shellcheck disable=SC2086
  (cd "$d" && "$CSRNATSS" call "$F/$c/cs" -i "$F/$c/in" -o out $g $ARGS $opt "$@" \
    > /dev/null 2> err.txt; echo $? > exit.txt)
}
col() {  # col <file> <position> <column>: column of the cluster at a position
  awk -F'\t' -v p="$2" -v c="$3" '$3 <= p && $4 >= p {print $c; exit}' "$1"
}

echo "Fixes, each shown on a hand-made case (HOMER's behaviour with -homerCompat):"

# 1. Ties between equally high candidates follow position, not qsort().
"$CSRNATSS" findpeaks "$F/ties/cs" -size 100 -tagThreshold 3 -L 0 > "$F/ties/default.txt" 2> /dev/null
check "ties: the leftmost of two equal candidates is kept" \
  grep -q $'\tc1\t950\t1050\t+' "$F/ties/default.txt"

# 2. Overlaps missed by mergePeaks after resizing.
call_case cobound compat -genome none
call_case cobound default -genome none
check "cobound: HOMER keeps an overlapping exon as a false positive" \
  test -f "$F/cobound/compat/out.inputDistribution.txt"
check "cobound: by default it is excluded" \
  grep -q "Total FP (exon) regions: 0" "$F/cobound/default/out.stats.txt"

# 3. Ratios from rounded counts.
call_case rounding compat -genome none
call_case rounding default -genome none
expect=$(awk 'BEGIN{printf "%.15g", log((3e7/3e6 + 1)/(1e7/3e6 + 1))/log(2)}')
check "rounding: HOMER's ratio uses the printed 3.33" \
  test "$(col "$F/rounding/compat/out.alltss.txt" 5000 13)" = 1.3450645936853
check "rounding: by default it uses 10/3" \
  test "$(col "$F/rounding/default/out.alltss.txt" 5000 13)" = "$expect"
check "rounding: the printed counts are the same" \
  test "$(col "$F/rounding/compat/out.alltss.txt" 5000 9)" = "$(col "$F/rounding/default/out.alltss.txt" 5000 9)"

# 4. Regions starting before the chromosome.
call_case negstart compat -genome none
call_case negstart default -genome none
check "negstart: HOMER drops the antisense window of a cluster at 100" \
  test "$(col "$F/negstart/compat/out.alltss.txt" 100 17)" = na
check "negstart: by default its antisense reads are counted" \
  test "$(col "$F/negstart/default/out.alltss.txt" 100 17)" = 50.00
check "negstart: HOMER drops the annotated TSS at 100" \
  test "$(col "$F/negstart/compat/out.alltss.txt" 100 11)" = firstExon
check "negstart: by default the cluster is annotated as a TSS" \
  test "$(col "$F/negstart/default/out.alltss.txt" 100 11)" = tss

# 5. Sequences: the last position, and CRLF FASTA files.
for g in genome genome.crlf; do
  call_case sequence "compat.$g" -genome "$F/$g.fa" -homerCompat
  call_case sequence "default.$g" -genome "$F/$g.fa"
done
lastrow() { tail -n 1 "$1" | cut -f2-5; }
check "sequence: HOMER's last frequency row is empty" \
  test "$(lastrow "$F/sequence/compat.genome/out.tss.txt.freq.tsv")" = $'0\t0\t0\t0'
check "sequence: by default it is counted" \
  test "$(lastrow "$F/sequence/default.genome/out.tss.txt.freq.tsv")" != $'0\t0\t0\t0'
check "sequence: HOMER reads CRs in a CRLF FASTA as N" \
  bash -c "! cmp -s <(tail -n +2 '$F/sequence/compat.genome/out.tss.txt.freq.tsv') <(tail -n +2 '$F/sequence/compat.genome.crlf/out.tss.txt.freq.tsv')"
check "sequence: by default CRLF and LF give the same frequencies" \
  cmp -s <(tail -n +2 "$F/sequence/default.genome/out.tss.txt.freq.tsv") \
         <(tail -n +2 "$F/sequence/default.genome.crlf/out.tss.txt.freq.tsv")

# 6. Perl's fatal errors.
call_case report compat -genome none
call_case report default -genome none
check "report: with no valid cluster HOMER dies mid-report" \
  bash -c "[ \$(cat '$F/report/compat/exit.txt') != 0 ] && ! grep -q Fraction '$F/report/compat/out.stats.txt'"
check "report: by default the report is complete, with NA" \
  bash -c "[ \$(cat '$F/report/default/exit.txt') = 0 ] && grep -q 'Fraction Promoter-Distal TSS clusters: NA' '$F/report/default/out.stats.txt'"
call_case rounding pc0.compat -genome none -pseudoCount 0 -homerCompat
call_case rounding pc0.default -genome none -pseudoCount 0
check "report: -pseudoCount 0 with a zero count kills HOMER before any output" \
  bash -c "[ \$(cat '$F/rounding/pc0.compat/exit.txt') != 0 ] && ! ls '$F/rounding/pc0.compat'/out.* 2> /dev/null"
check "report: by default -pseudoCount 0 is refused as an option" \
  grep -q "pseudoCount must be greater than 0" "$F/rounding/pc0.default/err.txt"

# 7. A read at the start of identical windows; the gene table; the header.
call_case edges compat -genome none
call_case edges default -genome none
check "edges: HOMER counts the edge read for one of two identical regions" \
  test "$(tail -n +2 "$F/edges/compat/out.inputDistribution.txt" | wc -l | tr -d ' ')" = 2
check "edges: by default both get it" \
  test "$(tail -n +2 "$F/edges/default/out.inputDistribution.txt" | wc -l | tr -d ' ')" = 1
call_case genes default -genome none
check "genes: the closest gene keeps its biotype" \
  test "$(col "$F/genes/default/out.alltss.txt" 7000 25)" = protein_coding
check "header: findpeaks reports the tag threshold by default" \
  grep -q "^# Manual tag threshold" "$F/ties/default.txt"
check "header: but not with -homerCompat" \
  bash -c "! '$CSRNATSS' findpeaks '$F/ties/cs' -size 100 -tagThreshold 3 -L 0 -homerCompat 2> /dev/null | grep -q 'Manual tag'"


# 4 again, with RNA-seq: the -rnaRegion window of the cluster at 100.
call_case negstart rna.compat -genome none -rna "$F/negstart/rna" -homerCompat
call_case negstart rna.default -genome none -rna "$F/negstart/rna"
check "negstart: HOMER keeps the 150 bp RNA-seq count when -rnaRegion starts before 0" \
  test "$(col "$F/negstart/rna.compat/out.alltss.txt" 100 10)" = 100.00
check "negstart: by default the -rnaRegion window is counted" \
  test "$(col "$F/negstart/rna.default/out.alltss.txt" 100 10)" = 40.00

# 8. -noFilterRNA and -rnaseqStrand, which HOMER ignores.
call_case rnaopts compat -genome none -rna "$F/rnaopts/rna" -noFilterRNA -rnaseqStrand -
call_case rnaopts plus -genome none -rna "$F/rnaopts/rna"
call_case rnaopts nofilter -genome none -rna "$F/rnaopts/rna" -noFilterRNA
call_case rnaopts minus -genome none -rna "$F/rnaopts/rna" -rnaseqStrand -
call_case rnaopts both -genome none -rna "$F/rnaopts/rna" -rnaseqStrand both
check "rnaopts: HOMER filters on RNA-seq despite -noFilterRNA" \
  test "$(col "$F/rnaopts/compat/out.alltss.txt" 5000 26)" = FP-overRNA
check "rnaopts: HOMER counts the RNA strand despite -rnaseqStrand -" \
  test "$(col "$F/rnaopts/compat/out.alltss.txt" 10000 26)" = valid
check "rnaopts: by default RNA-seq upstream on the same strand filters" \
  test "$(col "$F/rnaopts/plus/out.alltss.txt" 5000 26)" = FP-overRNA
check "rnaopts: -noFilterRNA keeps the cluster and says so" \
  bash -c "[ \"\$(awk -F'\t' '\$3 <= 5000 && \$4 >= 5000 {print \$26}' '$F/rnaopts/nofilter/out.alltss.txt')\" = valid ] &&
    grep -q 'RNA-seq was not used to filter' '$F/rnaopts/nofilter/out.stats.txt'"
check "rnaopts: -rnaseqStrand - counts the other strand" \
  bash -c "[ \"\$(awk -F'\t' '\$3 <= 10000 && \$4 >= 10000 {print \$26}' '$F/rnaopts/minus/out.alltss.txt')\" = FP-overRNA ] &&
    [ \"\$(awk -F'\t' '\$3 <= 5000 && \$4 >= 5000 {print \$26}' '$F/rnaopts/minus/out.alltss.txt')\" = valid ]"
check "rnaopts: -rnaseqStrand both counts both" \
  test "$(col "$F/rnaopts/both/out.alltss.txt" 10000 10)" = 200.00

echo
echo "Shape metrics and read features (worked out by hand):"
SH="$F/shape"
(cd "$SH" && "$CSRNATSS" shape cs cs2 -regions regions.bed -genome genome.fa \
  -thick q1_q9,q5,max,median -o t > /dev/null 2>&1 &&
  "$CSRNATSS" shape cs -regions regions.bed -scale 0.5 -o s > /dev/null 2>&1)
shp() {  # shp <file> <region> <sample> <column>: one value of shape.txt
  awk -F'\t' -v r="$2" -v s="$3" -v c="$4" '/^#/ {next}
    $1 == "chr" {for (i = 1; i <= NF; i++) col[$i] = i; next}
    $4 == r && $6 == s {print $col[c]}' "$1"
}
expect() {  # expect <description> <file> <region> <sample> <column=value>...
  local what=$1 f=$2 r=$3 smp=$4 ok=1 kv; shift 4
  for kv in "$@"; do
    [ "$(shp "$f" "$r" "$smp" "${kv%%=*}")" = "${kv#*=}" ] || ok=0
  done
  check "$what" test $ok = 1
}
T="$SH/t.shape.txt"
expect "shape: the first of two tied maxima, and minScore" "$T" R1 cs maxPos=1000 maxScore=6 \
  shannon=1.00424247305408 simpson=0.612244897959184
expect "shape: percentiles use every score" "$T" R1 cs pct1e-99=995 pct0.1=995 pct0.2=1000 \
  pct0.5=1000 pct0.8=1003 pct0.9=1003 pct1=1010
expect "shape: on the - strand ties still go to the lowest coordinate" "$T" R2 cs maxPos=4990 \
  shannon=0.693147180559945 simpson=0.5 pct0.5=4990 pct0.8=5000
expect "shape: a single position has entropy 0" "$T" R2 cs2 shannon=0 simpson=0 pct1=4990
expect "shape: no reads gives NA" "$T" R3 cs maxPos=NA shannon=NA pct0.5=NA reads=0 \
  topPositionFrac=NA medianLength=NA
expect "shape: only scores below minScore give NA entropy" "$T" R4 cs maxPos=9005 shannon=NA \
  simpson=NA pct1=9007
expect "shape: -scale counts as the bigWig holds them" "$SH/s.shape.txt" R1 cs maxScore=3 \
  shannon=1.00424247305408 pct1=1010
expect "shape: the bigWig drops a two-decimal 0.05" "$SH/s.shape.txt" R4 cs maxScore=0.125 pct1=9005
expect "features: initiator and YR fractions (+ strand)" "$T" R1 cs initiatorM1=C initiatorP1=G \
  YRFrac=0.833333332988399 purineP1Frac=0.972222221819799
expect "features: initiator on the - strand" "$T" R2 cs initiatorM1=T initiatorP1=G YRFrac=1 purineP1Frac=1
expect "features: concentration" "$T" R1 cs positions=4 topPositionFrac=0.4166666664942
expect "features: read lengths" "$T" R1 cs medianLength=22 topLengthFrac=0.763888888572699 \
  top2LengthFrac=0.902777777404099 sRNAFrac=0.763888888572699
expect "features: an even split averages the two middle lengths" "$T" R2 cs medianLength=22 \
  topLengthFrac=0.5 sRNAFrac=1
expect "features: duplication" "$T" R1 cs fragmentsPerRead=0.3472222220785 singletonFragmentFrac=0.2
expect "features: NA without a genome" "$SH/s.shape.txt" R1 cs initiatorM1=NA YRFrac=NA
check "thick BEDs: q1_q9 spans the reads, thick from the 0.1 to the 0.9 percentile" \
  cmp -s "$SH/t.cs.thick_q1_q9.bed" <(printf 'c1\t994\t1010\tR1\t0\t+\t994\t1003\nc1\t4989\t5000\tR2\t0\t-\t4989\t5000\nc1\t9004\t9007\tR4\t0\t+\t9004\t9007\n')
check "thick BEDs: max takes the library with the highest maxScore" \
  cmp -s "$SH/t.thick_max.bed" <(printf 'c1\t989\t1015\tR1\t0\t+\t1002\t1003\nc1\t4984\t5005\tR2\t0\t-\t4989\t4990\nc1\t8999\t9010\tR4\t0\t+\t9004\t9005\n')
check "thick BEDs: the median of 1000 and 1003 rounds half to even" \
  cmp -s "$SH/t.thick_median.size1.bed" <(printf 'c1\t1001\t1002\tR1\t0\t+\t1001\t1002\nc1\t4989\t4990\tR2\t0\t-\t4989\t4990\nc1\t9004\t9005\tR4\t0\t+\t9004\t9005\n')
# call's shape.txt agrees with the shape command on the same clusters, and
# leaves every other file as it was.
call_case shape default -genome "$SH/genome.fa" -L 0
call_case shape noshape -genome "$SH/genome.fa" -L 0 -noShape
check "call: shape.txt is the only addition" bash -c "cd '$SH' && [ -f default/out.shape.txt ] && [ ! -f noshape/out.shape.txt ] &&
  for f in \$(cd noshape && ls out.*); do
    if [ \$f = out.stats.txt ]; then cmp -s <(grep -v '^cmd = \|^Random' default/\$f) <(grep -v '^cmd = \|^Random' noshape/\$f) || exit 1
    else cmp -s default/\$f noshape/\$f || exit 1; fi
  done"
awk -F'\t' 'NR > 1 {split($1, a, "[:,-]"); print $2 "\t" $3 - 1 "\t" $4 "\t" $1 "\t0\t" $5}' \
  "$SH/default/out.alltss.txt" > "$SH/clusters.bed"
(cd "$SH" && "$CSRNATSS" shape cs -regions clusters.bed -genome genome.fa -o c > /dev/null 2>&1)
check "call: shape.txt matches the shape command on its clusters" \
  test -s "$SH/c.shape.txt" -a "$(grep -vc '^#' "$SH/c.shape.txt")" -gt 2 -a \
  "$(cmp -s <(grep -v '^#' "$SH/default/out.shape.txt" | tail -n +2 | cut -f2-25 | sort) \
         <(grep -v '^#' "$SH/c.shape.txt" | tail -n +2 | cut -f7-30 | sort) && echo same)" = same
call_case shape compat -genome "$SH/genome.fa" -L 0 -homerCompat
call_case shape compat.shape -genome "$SH/genome.fa" -L 0 -homerCompat -shape
check "call: -homerCompat writes shape.txt only with -shape" \
  bash -c "[ ! -f '$SH/compat/out.shape.txt' ] && [ -f '$SH/compat.shape/out.shape.txt' ]"

echo
echo "Duplicate clusters, read filters and the sensitive tier:"
"$CSRNATSS" findpeaks "$F/dups/cs" -size 100 -tagThreshold 3 -L 0 -minDist 50 -homerCompat 2> /dev/null |
  grep -v '^#' > "$F/dups/compat.txt"
"$CSRNATSS" findpeaks "$F/dups/cs" -size 100 -tagThreshold 3 -L 0 -minDist 50 2> /dev/null |
  grep -v '^#' > "$F/dups/default.txt"
check "dups: HOMER reports two clusters at 1053-1153" \
  test "$(grep -c $'\tc1\t1053\t1153\t+' "$F/dups/compat.txt")" = 2
check "dups: by default only the one with the higher score" \
  bash -c "[ \$(grep -c \$'\tc1\t1053\t1153\t+\t190.0' '$F/dups/default.txt') = 1 ] &&
    [ \$(grep -c \$'\tc1\t1053\t1153\t+' '$F/dups/default.txt') = 1 ]"
FI="$F/filters"
call_case filters default -genome "$FI/genome.fa" -L 0
call_case filters compat -genome "$FI/genome.fa" -L 0
call_case filters off -genome "$FI/genome.fa" -L 0 -coreMinMedianLength none -coreFilterSpikes no
call_case filters yr -genome "$FI/genome.fa" -L 0 -coreMinYRFrac 0.5 -coreMinMedianLength none -coreFilterSpikes no
call_case filters compat.yr -genome "$FI/genome.fa" -L 0 -coreMinYRFrac 0.5 -homerCompat
call_case filters nogenome -genome none -L 0 -coreMinYRFrac 0.5
call_case filters nogenome.sens -genome none -L 0 -sensitive
call_case filters nosens -genome "$FI/genome.fa" -L 0 -sensitiveL 1
statuses() {  # statuses <dir>: TSS status of the clusters at 3000, 7000, 11000 and 15000
  local p
  for p in 3000 7000 11000 15000; do printf '%s ' "$(col "$1/out.alltss.txt" $p 26)"; done
}
check "filters: by default spikes and short reads are removed" \
  test "$(statuses "$FI/default")" = "FP-spike valid FP-readLength valid "
check "filters: none with -homerCompat" \
  test "$(statuses "$FI/compat")" = "valid valid valid valid "
check "filters: each can be turned off" \
  test "$(statuses "$FI/off")" = "valid valid valid valid "
check "filters: -coreMinYRFrac removes the clusters without an initiator" \
  test "$(statuses "$FI/yr")" = "FP-YRFrac valid valid FP-YRFrac "
check "filters: refused with -homerCompat" grep -q "not available with -homerCompat" "$FI/compat.yr/err.txt"
check "filters: -coreMinYRFrac needs a genome" grep -q "coreMinYRFrac needs the genome" "$FI/nogenome/err.txt"
check "filters: so does -sensitive, for its YRFrac filter" \
  grep -q "sensitiveMinYRFrac needs the genome" "$FI/nogenome.sens/err.txt"
check "filters: the -sensitive... options need -sensitive" grep -q "need -sensitive" "$FI/nosens/err.txt"

# The tiers of -sensitive are what a core run and a sensitive run give, with
# overlapping valid clusters resolved by -tierOverlap.
TI="$OUT/tiered"
mkdir -p "$TI"
PT="-genome $DATA/genome.fa -gtf $DATA/annotation.gtf -size 100 -ntagThreshold 3 -pseudoCount 1 -defaultLog2Fold 1 -L 2 -includeSingleExons"
tcall() {  # tcall <prefix> [args]
  local o=$1; shift
  # shellcheck disable=SC2086
  (cd "$TI" && "$CSRNATSS" call "$DATA/tagdir/condA_csrna1" -i "$DATA/tagdir/condA_input1" -o "$o" $PT "$@" \
    > /dev/null 2>&1)
}
tcall core
tcall sens -L 0 -ntagThreshold 1 -coreMinYRFrac 0.5
for m in core sensitive both; do
  tcall "tier.$m" -sensitive -sensitiveNtagThreshold 1 -tierOverlap $m
  awk -F'\t' -v mode=$m '
    function over(a, b) { return c[a] == c[b] && d[a] == d[b] && s[a] <= e[b] && e[a] >= s[b] }
    FNR == 1 { f++; next }
    { k = f ":" $1; c[k] = $2; s[k] = $3; e[k] = $4; d[k] = $5 }
    f == 1 { core[$1] = 1; if ($26 == "valid") vc[k] = 1; next }
    # A cluster both tiers found is core, or with -tierOverlap sensitive sensitive
    ($1 in core) && mode == "sensitive" { delete vc["1:" $1]; if ($26 == "valid") vs[k] = 1; next }
    !($1 in core) && $26 == "valid" { vs[k] = 1 }
    END {
      for (a in vc) { keep = 1; if (mode == "sensitive") for (b in vs) if (over(a, b)) keep = 0
        if (keep) print substr(a, 3) "\tcore" }
      for (a in vs) { keep = 1; if (mode == "core") for (b in vc) if (over(a, b)) keep = 0
        if (keep) print substr(a, 3) "\tsensitive" }
    }' "$TI/core.alltss.txt" "$TI/sens.alltss.txt" | sort > "$TI/expected.$m.txt"
  awk -F'\t' 'NR > 1 && $26 == "valid" {print $1 "\t" $33}' "$TI/tier.$m.alltss.txt" | sort > "$TI/got.$m.txt"
  check "tiers: valid clusters with -tierOverlap $m as worked out from two runs" \
    bash -c "grep -q 'sensitive$' '$TI/got.$m.txt' && cmp -s '$TI/expected.$m.txt' '$TI/got.$m.txt'"
done
for m in core sensitive both; do
  call_case tiers "$m" -genome none -L 2 -sensitive -sensitiveMinYRFrac none -tierOverlap "$m"
done
tiers() {  # tiers <dir>: status and tier of the clusters at 5000 and 5070
  printf '%s %s ' "$(col "$1/out.alltss.txt" 5000 26)" "$(col "$1/out.alltss.txt" 5000 33)"
  awk -F'\t' '$3 > 5000 && $3 <= 5070 && $4 >= 5070 {printf "%s %s", $26, $33}' "$1/out.alltss.txt"
}
check "tiers: -tierOverlap core drops the overlapping sensitive cluster" \
  test "$(tiers "$F/tiers/core")" = "valid core overlapsCore sensitive"
check "tiers: -tierOverlap sensitive takes the cluster both tiers found as sensitive" \
  test "$(tiers "$F/tiers/sensitive")" = "valid sensitive valid sensitive"
check "tiers: -tierOverlap both keeps both" \
  test "$(tiers "$F/tiers/both")" = "valid core valid sensitive"
check "tiers: -sensitive keeps the thresholds and core calls of a plain run" \
  bash -c "cmp -s <(grep -E 'log2 fold vs|Total (TP|FP)' '$TI/core.stats.txt') \
                  <(grep -E 'log2 fold vs|Total (TP|FP)' '$TI/tier.core.stats.txt') &&
    cmp -s <(tail -n +2 '$TI/core.alltss.txt' | cut -f1,26 | sort) \
           <(awk -F'\t' 'NR > 1 && \$33 == \"core\"' '$TI/tier.core.alltss.txt' | cut -f1,26 | sort)"
refused() {  # refused <message> <args...>: call on the synthetic data stops with message
  local msg=$1; shift
  # shellcheck disable=SC2086
  local out
  out=$("$CSRNATSS" call "$DATA/tagdir/condA_csrna1" -i "$DATA/tagdir/condA_input1" -o "$TI/refused" $PT "$@" \
    2>&1 >/dev/null)
  grep -q -- "$msg" <<< "$out"
}
check "options: -sensitiveLP is refused while the sensitive tier uses -L 0" \
  refused "sensitiveLP has no effect" -sensitive -sensitiveLP 1e-3
check "options: -LP is refused with -L 0" refused "LP has no effect" -L 0 -LP 1e-3
check "options: -minDist below 1 is refused" refused "minDist must be a whole number" -minDist 0
check "options: a filter value that is not a number is refused" \
  refused "coreMinMedianLength must be a number" -coreMinMedianLength 24nt
check "tiers: every core cluster and each other sensitive one is reported once" \
  test "$(tail -n +2 "$TI/tier.both.alltss.txt" | cut -f1 | sort | uniq -d | wc -l | tr -d ' ') $(($(wc -l < "$TI/tier.both.alltss.txt") - 1))" = \
       "0 $(cat "$TI/core.alltss.txt" "$TI/sens.alltss.txt" | grep -v '^#' | cut -f1 | sort -u | wc -l | tr -d ' ')"

echo
echo "Determinism and independence of input order:"
SYN="$DATA/tagdir"
P0="-size 100 -ntagThreshold 3 -pseudoCount 1.0 -defaultLog2Fold 1 -L 2 -includeSingleExons"
run_syn() {  # run_syn <dir> <cs> <in> <gtf> [binary]
  mkdir -p "$1"
  # shellcheck disable=SC2086
  (cd "$1" && "${5:-$CSRNATSS}" call "$2" -i "$3" -o out -genome "$DATA/genome.fa" -gtf "$4" $P0 \
    > /dev/null 2>&1)
}
same() {  # same <dir a> <dir b>: identical outputs apart from paths and cmd
  local a=$1 b=$2 f
  [ "$(cd "$a" && ls out.*)" = "$(cd "$b" && ls out.*)" ] || return 1
  for f in $(cd "$a" && ls out.*); do
    case $f in
      out.stats.txt) cmp -s <(grep -v '^cmd = \|^Random\|reads: ' "$a/$f") \
                            <(grep -v '^cmd = \|^Random\|reads: ' "$b/$f") || return 1 ;;
      out.tss.txt.freq.tsv) cmp -s <(tail -n +2 "$a/$f") <(tail -n +2 "$b/$f") || return 1 ;;
      *) cmp -s "$a/$f" "$b/$f" || return 1 ;;
    esac
  done
}
run_syn "$OUT/det1" "$SYN/condA_csrna1" "$SYN/condA_input1" "$DATA/annotation.gtf"
run_syn "$OUT/det2" "$SYN/condA_csrna1" "$SYN/condA_input1" "$DATA/annotation.gtf"
check "two runs give byte-identical files" \
  bash -c "for f in \$(cd '$OUT/det1' && ls out.*); do cmp -s '$OUT/det1'/\$f '$OUT/det2'/\$f || exit 1; done"

# The same data with tag records and GTF lines in random order.
for lib in condA_csrna1 condA_input1; do
  mkdir -p "$OUT/shuffled/$lib"
  cp "$SYN/$lib/tagInfo.txt" "$OUT/shuffled/$lib/"
  for t in "$SYN/$lib"/*.tags.tsv; do
    awk 'BEGIN{srand(3)} {print rand() "\t" $0}' "$t" | sort -k1,1 | cut -f2- \
      > "$OUT/shuffled/$lib/$(basename "$t")"
  done
done
awk 'BEGIN{srand(5)} {print rand() "\t" $0}' "$DATA/annotation.gtf" | sort -k1,1 | cut -f2- \
  > "$OUT/shuffled/annotation.gtf"
run_syn "$OUT/shuf" "$OUT/shuffled/condA_csrna1" "$OUT/shuffled/condA_input1" "$OUT/shuffled/annotation.gtf"
check "shuffled tag files and GTF give the same output" same "$OUT/det1" "$OUT/shuf"

# A gzipped GTF gives the same output; -homerCompat refuses it, as HOMER finds no features.
mkdir -p "$OUT/gtfgz"
gzip -c "$DATA/annotation.gtf" > "$OUT/gtfgz/annotation.gtf.gz"
run_syn "$OUT/gtfgz/run" "$SYN/condA_csrna1" "$SYN/condA_input1" "$OUT/gtfgz/annotation.gtf.gz"
check "a gzipped GTF gives the same output" same "$OUT/det1" "$OUT/gtfgz/run"
check "with -homerCompat a gzipped GTF is refused" bash -c "'$CSRNATSS' call '$SYN/condA_csrna1' \
  -i '$SYN/condA_input1' -o '$OUT/gtfgz/compat' -gtf '$OUT/gtfgz/annotation.gtf.gz' -homerCompat 2>&1 |
  grep -q 'gzip-compressed'"

# Read lengths beyond 127 in an unsorted file: HOMER's sort compares them as
# char, so its merged tags depend on the record order.
mkdir -p "$OUT/edge0"
tar -xzf "$DATA/edge.tar.gz" -C "$OUT/edge0"
for seed in 1 2; do
  mkdir -p "$OUT/longreads$seed"
  cp "$OUT/edge0/longreads/tagInfo.txt" "$OUT/longreads$seed/"
  for t in "$OUT/edge0/longreads"/*.tags.tsv; do
    awk -v s=$seed 'BEGIN{srand(s)} {print rand() "\t" $0}' "$t" | sort -k1,1 | cut -f2- \
      > "$OUT/longreads$seed/$(basename "$t")"
  done
  "$CSRNATSS" findpeaks "$OUT/longreads$seed" -size 100 -L 2 -ntagThreshold 3 -minDist 50 2> /dev/null |
    grep -v '^# cmd\|^# tag directory' > "$OUT/longreads$seed.txt"
done
check "two orders of the same tag records give the same peaks" \
  cmp -s "$OUT/longreads1.txt" "$OUT/longreads2.txt"

echo
echo "Independence of the C library's qsort() (csrnatss built with a shell sort):"
ALT="$OUT/csrnatss_altsort"
mkdir -p "$OUT/altobj"
ok=1
for src in "$SCRIPT_DIR"/../src/*.c; do
  $CC -std=gnu99 -O2 -I"$SCRIPT_DIR/../src" -include "$SCRIPT_DIR/altsort.h" \
    -Dqsort=csr_alt_qsort -c "$src" -o "$OUT/altobj/$(basename "$src" .c).o" || ok=0
done
$CC -O2 -c "$SCRIPT_DIR/altsort.c" -o "$OUT/altobj/altsort.o" || ok=0
$CC "$OUT/altobj"/*.o -o "$ALT" -lz -lm -lpthread || ok=0
check "the alternative-sort build compiles" test $ok = 1
run_syn "$OUT/alt" "$SYN/condA_csrna1" "$SYN/condA_input1" "$DATA/annotation.gtf" "$ALT"
check "call gives the same output with the other sort" same "$OUT/det1" "$OUT/alt"
mkdir -p "$OUT/edge"
tar -xzf "$DATA/edge.tar.gz" -C "$OUT/edge"
for d in "$OUT"/edge/*/; do
  name=$(basename "$d")
  [ -f "$d/tagInfo.txt" ] || continue
  "$CSRNATSS" findpeaks "$d" -size 100 -L 2 -ntagThreshold 3 -minDist 50 2> /dev/null |
    grep -v '^# cmd' > "$OUT/edge/$name.a.txt"
  "$ALT" findpeaks "$d" -size 100 -L 2 -ntagThreshold 3 -minDist 50 2> /dev/null |
    grep -v '^# cmd' > "$OUT/edge/$name.b.txt"
  check "findpeaks on $name gives the same output with the other sort" \
    cmp -s "$OUT/edge/$name.a.txt" "$OUT/edge/$name.b.txt"
done
"$CSRNATSS" findpeaks "$F/ties/cs" -size 100 -tagThreshold 3 -L 0 2> /dev/null | grep -v '^# cmd' > "$OUT/ties.a"
"$ALT" findpeaks "$F/ties/cs" -size 100 -tagThreshold 3 -L 0 2> /dev/null | grep -v '^# cmd' > "$OUT/ties.b"
check "the tie case gives the same peak with the other sort" cmp -s "$OUT/ties.a" "$OUT/ties.b"

echo
echo "Threads (-cpu 1, 2, 4 and 8 give the same files):"
bash "$SCRIPT_DIR/make_multichr.sh" "$OUT/multi"
M="$OUT/multi"
threads_call() {  # threads_call <name> <cs> <in|-> <genome> [args]: call in both modes
  local name=$1 cs=$2 in=$3 genome=$4 m c d iopt=""; shift 4
  [ "$in" != - ] && iopt="-i $in"
  for m in default compat; do
    for c in 1 2 4 8; do
      d="$OUT/threads/$name.$m.$c"
      mkdir -p "$d"
      # shellcheck disable=SC2086
      (cd "$d" && "$CSRNATSS" call "$cs" $iopt -o out -genome "$genome" $P0 "$@" -cpu $c \
        $([ $m = compat ] && echo -homerCompat) > /dev/null 2>&1)
    done
    check "call on $name ($m)" bash -c "for c in 2 4 8; do
      [ \"\$(cd '$OUT/threads/$name.$m.1' && ls out.*)\" = \"\$(cd '$OUT/threads/$name.$m.'\$c && ls out.*)\" ] || exit 1
      for f in \$(cd '$OUT/threads/$name.$m.1' && ls out.*); do
        cmp -s <(grep -v '^cmd = ' '$OUT/threads/$name.$m.1/'\$f) \
               <(grep -v '^cmd = ' '$OUT/threads/$name.$m.'\$c/\$f) || exit 1
      done
    done"
  done
}
threads_call synthetic "$SYN/condA_csrna1" "$SYN/condA_input1" "$DATA/genome.fa" -gtf "$DATA/annotation.gtf"
threads_call multi "$M/multi_cs" "$M/multi_in" "$M/multi_genome.fa" -gtf "$M/multi_genes.gtf"
threads_call multi.nogtf "$M/multi_cs" "$M/multi_in" "$M/multi_genome.fa"
threads_call multi.noinput "$M/multi_cs" - none -gtf "$M/multi_genes.gtf"
threads_call multi.rna "$M/multi_cs" "$M/multi_in" "$M/multi_genome.fa" -gtf "$M/multi_genes.gtf" \
  -rna "$M/multi_rna" -shape
threads_call multi.rnastrand "$M/multi_cs" - none -rna "$M/multi_rna" -rnaseqStrand both
for c in 1 4; do
  mkdir -p "$OUT/threads/tier.$c"
  (cd "$OUT/threads/tier.$c" && "$CSRNATSS" call "$M/multi_cs" -i "$M/multi_in" -o out -genome "$M/multi_genome.fa" \
    -gtf "$M/multi_genes.gtf" $P0 -sensitive -sensitiveNtagThreshold 1 -cpu $c > /dev/null 2>&1)
done
check "call on multi with -sensitive" bash -c "cd '$OUT/threads' && [ -s tier.1/out.alltss.txt ] &&
  for f in \$(cd tier.1 && ls out.*); do cmp -s <(grep -v '^cmd = ' tier.1/\$f) <(grep -v '^cmd = ' tier.4/\$f) || exit 1; done"
awk -F'\t' 'NR > 1 {print $2 "\t" $3 - 1 "\t" $4 "\t" $1 "\t0\t" $5}' \
  "$OUT/threads/multi.default.1/out.alltss.txt" > "$OUT/threads/multi.bed"
for c in 1 2 4 8; do
  (cd "$OUT/threads" && "$CSRNATSS" shape "$M/multi_cs" "$M/multi_in" -regions multi.bed \
    -genome "$M/multi_genome.fa" -scale 0.5,2 -thick q1_q9,q5,max,median -cpu $c -o shape$c \
    > /dev/null 2>&1)
done
check "shape on multi" bash -c "cd '$OUT/threads' && [ -s shape1.shape.txt ] && for c in 2 4 8; do
  for f in shape1.*; do cmp -s \$f shape\$c\${f#shape1} || exit 1; done; done"
check "the multi-chromosome case has clusters on four chromosomes" \
  test "$(tail -n +2 "$OUT/threads/multi.default.1/out.alltss.txt" | cut -f2 | sort -u | wc -l | tr -d ' ')" = 4
for d in "$M/multi_cs" "$M/multi_in" "$OUT"/edge/chrnames "$OUT"/edge/fractional; do
  for m in default compat; do
    for c in 1 2 4 8; do
      "$CSRNATSS" findpeaks "$d" -size 100 -L 2 -ntagThreshold 3 -cpu $c \
        $([ $m = compat ] && echo -homerCompat) 2> /dev/null |
        grep -v '^# cmd' > "$OUT/threads/fp.$(basename "$d").$m.$c.txt"
    done
    check "findpeaks on $(basename "$d") ($m)" bash -c "for c in 2 4 8; do
      cmp -s '$OUT/threads/fp.$(basename "$d").$m.1.txt' '$OUT/threads/fp.$(basename "$d").$m.'\$c.txt || exit 1
    done"
  done
done

echo
echo "Compressed output (-z):"
Z="$OUT/gzip"
mkdir -p "$Z"
zcall() {  # zcall <dir> [args]: call on the multi-chromosome case with RNA-seq
  local d=$1; shift
  mkdir -p "$Z/$d"
  (cd "$Z/$d" && "$CSRNATSS" call "$M/multi_cs" -i "$M/multi_in" -rna "$M/multi_rna" -o out \
    -genome "$M/multi_genome.fa" -gtf "$M/multi_genes.gtf" $P0 "$@" > /dev/null 2>&1)
}
zsame() {  # zsame <plain dir> <gz dir>: every file, decompressed, as written plainly
  local a=$1 b=$2 f
  [ "$(cd "$a" && ls | LC_ALL=C sort)" = "$(cd "$b" && ls | sed 's/\.gz$//' | LC_ALL=C sort)" ] || return 1
  for f in $(cd "$a" && ls); do
    if [ "$f" = out.stats.txt ]; then
      cmp -s <(grep -v '^cmd = ' "$a/$f") <(gzip -dc "$b/$f.gz" | grep -v '^cmd = ') || return 1
    else
      cmp -s "$a/$f" <(gzip -dc "$b/$f.gz") || return 1
    fi
  done
}
for m in default compat; do
  x=""; [ $m = compat ] && x="-homerCompat -shape"
  # shellcheck disable=SC2086
  zcall $m.plain $x
  # shellcheck disable=SC2086
  zcall $m.z1 $x -z
  # shellcheck disable=SC2086
  zcall $m.z2 $x -gzip -cpu 4
  check "call -z ($m): the same content" zsame "$Z/$m.plain" "$Z/$m.z1"
  check "call -z ($m): identical .gz files across runs and -cpu" bash -c "
    for f in \$(cd '$Z/$m.z1' && ls); do
      [ \$f = out.stats.txt.gz ] && continue
      cmp -s '$Z/$m.z1/'\$f '$Z/$m.z2/'\$f || exit 1
    done"
done
"$CSRNATSS" findpeaks "$M/multi_cs" -size 100 -L 2 -ntagThreshold 3 2> /dev/null |
  grep -v '^# cmd' > "$Z/fp.txt"
"$CSRNATSS" findpeaks "$M/multi_cs" -size 100 -L 2 -ntagThreshold 3 -z 2> /dev/null |
  gzip -dc | grep -v '^# cmd' > "$Z/fp.z.txt"
"$CSRNATSS" findpeaks "$M/multi_cs" -size 100 -L 2 -ntagThreshold 3 -z -o "$Z/fp.o.gz" 2> /dev/null
check "findpeaks -z: gzip on stdout and with -o" bash -c "cmp -s '$Z/fp.txt' '$Z/fp.z.txt' &&
  cmp -s '$Z/fp.txt' <(gzip -dc '$Z/fp.o.gz' | grep -v '^# cmd')"
mkdir -p "$Z/shape" "$Z/shape.z"
for d in shape shape.z; do
  (cd "$Z/$d" && "$CSRNATSS" shape "$M/multi_cs" -regions "$OUT/threads/multi.bed" \
    -thick q1_q9,max $([ $d = shape.z ] && echo -z) -o s > /dev/null 2>&1)
done
check "shape -z: the same content" zsame "$Z/shape" "$Z/shape.z"

echo
echo "$npass passed, $nfail failed"
[ "$nfail" -eq 0 ]
