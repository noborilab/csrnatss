#!/bin/bash
# Compare `csrnatss call` with HOMER's findcsRNATSS.pl on the jobs listed by
# call_jobs.sh. Each program runs in its own directory with output prefix
# "out", and the comparison is, per file:
#   out.tss.txt, out.alltss.txt   header line first, then rows sorted (HOMER
#                                 writes them in Perl hash order), all
#                                 columns except 21-25, the closest-TSS names
#                                 HOMER chooses in hash order among ties;
#                                 those are counted separately (TIES lines
#                                 in the results, also for HOMER vs HOMER)
#   out.stats.txt                 identical apart from the "cmd =" and
#                                 "Random number used" lines
#   out.tss.txt.freq.tsv,
#   out.inputDistribution.txt,
#   out.rnaDistribution.txt       identical
# plus the same set of out.* files and the same exit status. Run run.sh first
# (or set CSRNATSS_TEST_GEN) for the jobs on generated edge-case and gzipped
# tag directories.
#
# Requires findcsRNATSS.pl and HOMER's helpers on the PATH. Environment:
#   CSRNATSS_TEST_UPDATED, CSRNATSS_TEST_BAM2TD, CSRNATSS_TEST_SYNTH2,
#   CSRNATSS_TEST_FASTA, CSRNATSS_TEST_SYNTH_FASTA   data (see call_jobs.sh)
#   CSRNATSS_TEST_OUT    scratch directory (default tests/_out)
#   CSRNATSS_TEST_JOBS   parallel jobs (default: half the CPUs, at least 1)
#   CSRNATSS_TEST_SETS   labels to run (default "updated bam2td synthetic edge
#                        gtf synthgtf rna")
#   CSRNATSS_TEST_RNA, CSRNATSS_TEST_RNA_CSRNA, CSRNATSS_TEST_RNA_GTF,
#   CSRNATSS_TEST_RNA_FASTA  RNA-seq libraries for the rna jobs, with the
#                        csRNA libraries, GTF and genome they go with (see
#                        call_jobs.sh)
#   CSRNATSS_TEST_GTF    annotation for the gtf jobs (default: the Araport11
#                        GTF under ~/arabidopsis/ens); CSRNATSS_TEST_ENS_FASTA
#                        its genome, CSRNATSS_TEST_SYNTH_GTF the synthetic one
#   CSRNATSS_TEST_QUICK=1  only the pipeline's parameters
#   CSRNATSS_TEST_HOMER_TWICE=1  also run HOMER a second time and compare the
#                        two HOMER runs with the same rules
set -uo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
# Paths to the optional real-data sets, kept out of the repository.
[ -f "$SCRIPT_DIR/local.env" ] && . "$SCRIPT_DIR/local.env"
CSRNATSS=${CSRNATSS:-"$SCRIPT_DIR/../csrnatss"}
OUT=${CSRNATSS_TEST_OUT:-"$SCRIPT_DIR/_out"}/call
NCPU=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)
JOBS=${CSRNATSS_TEST_JOBS:-$(( NCPU / 2 > 0 ? NCPU / 2 : 1 ))}
TWICE=${CSRNATSS_TEST_HOMER_TWICE:-0}

if [ ! -x "$CSRNATSS" ]; then
  echo "csrnatss binary not found at $CSRNATSS; run make first." >&2
  exit 2
fi
if ! command -v findcsRNATSS.pl >/dev/null 2>&1; then
  echo "findcsRNATSS.pl was not found; put HOMER's bin/ on the PATH." >&2
  exit 2
fi
if [ -z "${CSRNATSS_TEST_BAM2TD:-}" ] && [ -d "${CSRNATSS_TEST_OUT:-$SCRIPT_DIR/_out}/bam2td" ]; then
  export CSRNATSS_TEST_BAM2TD="${CSRNATSS_TEST_OUT:-$SCRIPT_DIR/_out}/bam2td"
fi

rm -rf "$OUT"
mkdir -p "$OUT"
JOBLIST="$OUT/jobs.txt"
RESULTS="$OUT/results.txt"
SETS=${CSRNATSS_TEST_SETS:-"updated bam2td synthetic edge gtf synthgtf rna"}

# GTFs for the annotation jobs: the Araport11 annotation (decompressed, as
# HOMER cannot read gzip), a chromosome 5 subset of it and its single-exon
# transcripts.
GTFSRC=${CSRNATSS_TEST_GTF:-}
GTFDIR="${CSRNATSS_TEST_OUT:-$SCRIPT_DIR/_out}/gtf"
if [ -n "$GTFSRC" ] && [ -f "$GTFSRC" ]; then
  mkdir -p "$GTFDIR"
  if [ ! -s "$GTFDIR/araport11.gtf" ]; then
    case "$GTFSRC" in
      *.gz) gzip -cd "$GTFSRC" > "$GTFDIR/araport11.gtf" ;;
      *) cp "$GTFSRC" "$GTFDIR/araport11.gtf" ;;
    esac
    awk -F'\t' '$1 == "5" && $4 < 3000000' "$GTFDIR/araport11.gtf" > "$GTFDIR/chr5sub.gtf"
    awk -F'\t' 'NR == FNR { if ($3 == "exon" && match($9, /transcript_id "[^"]*"/)) n[substr($9, RSTART, RLENGTH)]++; next }
      match($9, /transcript_id "[^"]*"/) && n[substr($9, RSTART, RLENGTH)] == 1' \
      "$GTFDIR/araport11.gtf" "$GTFDIR/araport11.gtf" > "$GTFDIR/single.gtf"
  fi
  export CSRNATSS_TEST_GTFDIR="$GTFDIR"
fi
# The multi-chromosome case, unless run.sh made it already
GEN=${CSRNATSS_TEST_GEN:-"${CSRNATSS_TEST_OUT:-$SCRIPT_DIR/_out}"}
[ -d "$GEN/edge/multi_cs" ] || bash "$SCRIPT_DIR/make_multichr.sh" "$GEN/edge"
bash "$SCRIPT_DIR/call_jobs.sh" | awk -F'\t' -v sets=" $SETS " 'index(sets, " " $1 " ")' > "$JOBLIST"
: > "$RESULTS"
NJOBS=$(wc -l < "$JOBLIST" | tr -d ' ')
echo "Running $NJOBS findcsRNATSS.pl comparisons with $JOBS parallel jobs"

# compare_dirs <a> <b>: prints differences, returns non-zero if any
compare_dirs() {
  local a=$1 b=$2 bad=0 f
  if [ "$(cat "$a/exit.txt")" != "$(cat "$b/exit.txt")" ]; then
    echo "exit status: $(cat "$a/exit.txt") vs $(cat "$b/exit.txt")"; bad=1
  fi
  local fa fb
  fa=$(cd "$a" && ls out.* 2>/dev/null | tr '\n' ' ')
  fb=$(cd "$b" && ls out.* 2>/dev/null | tr '\n' ' ')
  if [ "$fa" != "$fb" ]; then
    echo "files: [$fa] vs [$fb]"; bad=1
  fi
  # Columns 21-25 name the closest annotated TSS, which HOMER picks in Perl
  # hash order among ties; they are compared separately (see ties_report).
  for f in out.tss.txt out.alltss.txt; do
    [ -f "$a/$f" ] && [ -f "$b/$f" ] || continue
    if ! cmp -s <(head -n 1 "$a/$f"; tail -n +2 "$a/$f" | cut -f1-20,26- | LC_ALL=C sort) \
                <(head -n 1 "$b/$f"; tail -n +2 "$b/$f" | cut -f1-20,26- | LC_ALL=C sort); then
      echo "$f differs"; bad=1
    fi
  done
  f=out.stats.txt
  if [ -f "$a/$f" ] && [ -f "$b/$f" ]; then
    if ! cmp -s <(grep -v '^cmd = \|^Random number used' "$a/$f") \
                <(grep -v '^cmd = \|^Random number used' "$b/$f"); then
      echo "$f differs"; bad=1
    fi
  fi
  for f in out.tss.txt.freq.tsv out.inputDistribution.txt out.rnaDistribution.txt; do
    if [ -f "$a/$f" ] && [ -f "$b/$f" ] && ! cmp -s "$a/$f" "$b/$f"; then
      echo "$f differs"; bad=1
    fi
  done
  return $bad
}

# ties_report <a> <b>: rows of out.alltss.txt whose closest-TSS columns
# (21 symbol, 22 distance, 23-24 gene and transcript, 25 type) differ
ties_report() {
  local a=$1 b=$2
  [ -f "$a/out.alltss.txt" ] && [ -f "$b/out.alltss.txt" ] || { echo "-"; return; }
  join -t $'\t' <(tail -n +2 "$a/out.alltss.txt" | cut -f1,21-25 | LC_ALL=C sort) \
                 <(tail -n +2 "$b/out.alltss.txt" | cut -f1,21-25 | LC_ALL=C sort) |
    awk -F'\t' '{n++; for (c = 2; c <= 6; c++) if ($c != $(c + 5)) d[c]++}
      END {printf "%d rows; differing: symbol %d, distance %d, gene %d, transcript %d, type %d",
        n, d[2], d[3], d[4], d[5], d[6]}'
}

run_one() {  # run_one <job number>
  local n=$1 line label cs in genome args hcs hin iopt hopt d
  line=$(sed -n "${n}p" "$JOBLIST")
  IFS=$'\t' read -r label cs in genome args hcs hin <<< "$line"
  [ -n "$hcs" ] || hcs=$cs
  [ -n "$hin" ] || hin=$in
  iopt=""
  hopt=""
  [ "$in" != "-" ] && iopt="-i $in" && hopt="-i $hin"
  d="$OUT/job$n"
  mkdir -p "$d/homer" "$d/csrnatss"
  # shellcheck disable=SC2086
  (cd "$d/homer" && findcsRNATSS.pl "$hcs" $hopt -o out -genome "$genome" $args \
    > run.log 2>&1; echo $? > exit.txt)
  # shellcheck disable=SC2086
  (cd "$d/csrnatss" && "$CSRNATSS" call "$cs" -homerCompat $iopt -o out -genome "$genome" $args \
    > run.log 2>&1; echo $? > exit.txt)
  # Where HOMER read other directories, its report names those paths.
  if [ "$hcs" != "$cs" ] && [ -f "$d/csrnatss/out.stats.txt" ]; then
    # (-rna paths are the same for both programs)
    awk -v a="($cs)" -v b="($hcs)" -v c="($in)" -v e="($hin)" \
      '{i = index($0, a); if (i) $0 = substr($0, 1, i - 1) b substr($0, i + length(a));
        i = index($0, c); if (i) $0 = substr($0, 1, i - 1) e substr($0, i + length(c)); print}' \
      "$d/csrnatss/out.stats.txt" > "$d/csrnatss/stats.tmp" && mv "$d/csrnatss/stats.tmp" "$d/csrnatss/out.stats.txt"
  fi
  local desc
  desc="$label $(basename "$cs") $( [ "$in" != - ] && basename "$in" || echo no-input) $( [ "$genome" = none ] && echo none || echo fasta) $args"
  local diffs
  diffs=$(compare_dirs "$d/homer" "$d/csrnatss")
  local ok=$?
  printf 'TIES\t%s\t%s\tcsrnatss vs HOMER: %s\n' "$label" "$desc" "$(ties_report "$d/homer" "$d/csrnatss")" >> "$RESULTS"
  if [ $ok -eq 0 ]; then
    printf 'PASS\t%s\t%s\n' "$label" "$desc" >> "$RESULTS"
  else
    printf 'FAIL\t%s\t%s\t(job%s: %s)\n' "$label" "$desc" "$n" "$(echo "$diffs" | tr '\n' ';')" >> "$RESULTS"
  fi
  if [ "$TWICE" = 1 ]; then
    mkdir -p "$d/homer2"
    # shellcheck disable=SC2086
    (cd "$d/homer2" && findcsRNATSS.pl "$hcs" $hopt -o out -genome "$genome" $args \
      > run.log 2>&1; echo $? > exit.txt)
    diffs=$(compare_dirs "$d/homer" "$d/homer2")
    local ok2=$?
    printf 'TIES\t%s\t%s\tHOMER vs HOMER: %s\n' "$label" "$desc" "$(ties_report "$d/homer" "$d/homer2")" >> "$RESULTS"
    if [ $ok2 -eq 0 ]; then
      printf 'HOMER-SAME\t%s\t%s\n' "$label" "$desc" >> "$RESULTS"
    else
      printf 'HOMER-DIFFERS\t%s\t%s\t(job%s: %s)\n' "$label" "$desc" "$n" "$(echo "$diffs" | tr '\n' ';')" >> "$RESULTS"
    fi
  fi
}
export -f run_one compare_dirs ties_report
export CSRNATSS OUT JOBLIST RESULTS TWICE

seq 1 "$NJOBS" | xargs -P "$JOBS" -I{} bash -c 'run_one "$1"' _ {}

npass=$(grep -c '^PASS' "$RESULTS" || true)
nfail=$(grep -c '^FAIL' "$RESULTS" || true)
echo
for label in updated bam2td synthetic edge gtf synthgtf rna; do
  t=$(awk -F'\t' -v l="$label" '($1=="PASS"||$1=="FAIL") && $2==l' "$RESULTS" | wc -l | tr -d ' ')
  p=$(awk -F'\t' -v l="$label" '$1=="PASS" && $2==l' "$RESULTS" | wc -l | tr -d ' ')
  [ "$t" -gt 0 ] && echo "  $label: $p / $t"
done
if [ "$TWICE" = 1 ]; then
  echo "  HOMER run twice: $(grep -c '^HOMER-SAME' "$RESULTS") identical, $(grep -c '^HOMER-DIFFERS' "$RESULTS") different"
fi
echo "$npass passed, $nfail failed (details in $RESULTS)"
if [ $((npass + nfail)) -ne "$NJOBS" ]; then
  echo "$((NJOBS - npass - nfail)) comparisons did not report a result" >&2
  exit 1
fi
if [ "$nfail" -gt 0 ]; then
  grep '^FAIL' "$RESULTS" | cut -f2-
  exit 1
fi
exit 0
