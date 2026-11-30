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
  -rna "$M/multi_rna"
threads_call multi.rnastrand "$M/multi_cs" - none -rna "$M/multi_rna" -rnaseqStrand both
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
echo "$npass passed, $nfail failed"
[ "$nfail" -eq 0 ]
