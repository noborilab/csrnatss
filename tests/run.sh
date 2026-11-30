#!/bin/bash
# Compare `csrnatss findpeaks` with HOMER's `findPeaks -style tss` on real and
# synthetic tag directories across a grid of parameters.
#
# Requires HOMER's findPeaks on the PATH (or FINDPEAKS=/path/to/findPeaks).
# Data locations can be overridden with these environment variables:
#
#   CSRNATSS_TEST_UPDATED  directory of tag directories built by bam2td and
#                          updated with `makeTagDirectory -update`
#   CSRNATSS_TEST_BAM2TD   directory of tag directories built by bam2td alone;
#                          if unset they are generated from CSRNATSS_TEST_BAMS
#                          (<lib>.sort.bam files) with BAM2TD
#   CSRNATSS_TEST_SYNTH    directory of small synthetic tag directories
#                          (default tests/data/tagdir)
#
# The synthetic and edge-case data ship in tests/data (the edge cases in
# edge.tar.gz, made by make_edge_dirs.sh from an Arabidopsis library). The real
# libraries are optional: set the variables above, or put them in
# tests/local.env (see local.env.example). The gzip set holds gzipped copies of
# a few directories (one of them with a multi-member file), compared with HOMER
# on the uncompressed originals. csrnatss runs with -cpu 1, 2, 4 and 8 in
# turn, and the edge set includes a multi-chromosome case (make_multichr.sh).
#   CSRNATSS_TEST_OUT      scratch directory for outputs (default tests/_out)
#   CSRNATSS_TEST_JOBS     parallel jobs (default: number of CPUs)
#   CSRNATSS_TEST_SETS     sets to run (default "updated bam2td synthetic edge
#                          gzip")
#   CSRNATSS_TEST_QUICK=1  only run the pipeline's parameters (-size 100 -L 2
#                          -ntagThreshold 3)
#
# A set whose directory does not exist is skipped with a message. Exit status
# is 1 if any comparison differs.
set -uo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
# Paths to the optional real-data sets, kept out of the repository.
[ -f "$SCRIPT_DIR/local.env" ] && . "$SCRIPT_DIR/local.env"
CSRNATSS=${CSRNATSS:-"$SCRIPT_DIR/../csrnatss"}
FINDPEAKS=${FINDPEAKS:-$(command -v findPeaks || true)}
UPDATED=${CSRNATSS_TEST_UPDATED:-}
BAMS=${CSRNATSS_TEST_BAMS:-}
SYNTH=${CSRNATSS_TEST_SYNTH:-"$SCRIPT_DIR/data/tagdir"}
OUT=${CSRNATSS_TEST_OUT:-"$SCRIPT_DIR/_out"}
JOBS=${CSRNATSS_TEST_JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)}
if [ -z "${BAM2TD:-}" ]; then
  BAM2TD=$(command -v bam2td || true)
fi
SETS=${CSRNATSS_TEST_SETS:-"updated bam2td synthetic edge gzip"}
LIBS="DS_csrna1 DS_csrna2 DS_input1 DS_input2 hen2_csrna1 hen2_csrna2 hen2_input1 hen2_input2"

if [ ! -x "$CSRNATSS" ]; then
  echo "csrnatss binary not found at $CSRNATSS; run make first." >&2
  exit 2
fi
if [ -z "$FINDPEAKS" ] || [ ! -x "$FINDPEAKS" ]; then
  echo "HOMER's findPeaks was not found; put HOMER's bin/ on the PATH." >&2
  exit 2
fi

mkdir -p "$OUT"
JOBLIST="$OUT/jobs.txt"
RESULTS="$OUT/results.txt"
: > "$JOBLIST"
: > "$RESULTS"

# Tag directories built by bam2td without the HOMER update step.
B2TD=${CSRNATSS_TEST_BAM2TD:-}
case " $SETS " in *" bam2td "*) want_b2td=1 ;; *) want_b2td=0 ;; esac
if [ -z "$B2TD" ] && [ $want_b2td = 1 ] && [ -d "$BAMS" ] && [ -n "$BAM2TD" ] && [ -x "$BAM2TD" ]; then
  B2TD="$OUT/bam2td"
  echo "Using $("$BAM2TD" --version) to build tag directories in $B2TD"
  mkdir -p "$B2TD"
  for lib in $LIBS; do
    bam="$BAMS/$lib.sort.bam"
    [ -f "$bam" ] || continue
    if [ ! -f "$B2TD/$lib/tagInfo.txt" ]; then
      echo "Building $lib with $BAM2TD"
      "$BAM2TD" "$B2TD/$lib" "$bam" -genome tair10 >/dev/null 2>&1 || {
        echo "bam2td failed for $lib" >&2; exit 2; }
    fi
  done
fi

# Parameter grid: the pipeline's settings and their neighbours.
GRID=()
for size in 100 150; do
  for L in 2 4; do
    for n in 3 5 15; do
      GRID+=("-size $size -L $L -ntagThreshold $n")
      GRID+=("-size $size -L $L -ntagThreshold $n -minDist 50")
    done
  done
done
# Options that findcsRNATSS.pl does not use but that the port supports.
EXTRA=(
  "-size 100 -L 0 -ntagThreshold 3"
  "-size 100 -L 0 -LP 1 -ntagThreshold 3"
  "-size 100 -L 2 -tagThreshold 2"
  "-size 100 -L 2 -ntagThreshold 3 -minDist 300"
  "-size 100 -L 2 -ntagThreshold 3 -localSize 4000 -LP 0.01"
  "-size 75 -L 3 -ntagThreshold 7 -minDist 20"
  "-size 101 -L 2 -ntagThreshold 3 -gsize 5e7 -norm 2e6"
)
if [ "${CSRNATSS_TEST_QUICK:-0}" = 1 ]; then
  GRID=("-size 100 -L 2 -ntagThreshold 3")
  EXTRA=()
fi

add_set() {  # add_set <label> <dir> <libs...>
  local label=$1 dir=$2; shift 2
  case " $SETS " in *" $label "*) ;; *) return ;; esac
  if [ -z "$dir" ] || [ ! -d "$dir" ]; then
    echo "Skipping $label: ${dir:-not set} not found"
    return
  fi
  local td args
  for td in "$@"; do
    [ -f "$dir/$td/tagInfo.txt" ] || continue
    for args in "${GRID[@]}" ${EXTRA[@]+"${EXTRA[@]}"}; do
      printf '%s\t%s\t%s\n' "$label" "$dir/$td" "$args" >> "$JOBLIST"
    done
  done
}

# Edge cases, shipped in data/edge.tar.gz (made by make_edge_dirs.sh).
EDGE="$OUT/edge"
rm -rf "$EDGE"
mkdir -p "$EDGE"
tar -xzf "$SCRIPT_DIR/data/edge.tar.gz" -C "$EDGE"
bash "$SCRIPT_DIR/make_multichr.sh" "$EDGE"

add_set updated "$UPDATED" $LIBS
add_set bam2td "$B2TD" $LIBS
if [ -d "$SYNTH" ]; then
  add_set synthetic "$SYNTH" $(cd "$SYNTH" && ls)
else
  add_set synthetic "$SYNTH"
fi
add_set edge "$EDGE" unsorted pairedend fractional chrnames longreads nogsize \
  multi_cs multi_in

# gzip: csrnatss reads <chr>.tags.tsv.gz, HOMER reads the plain original.
gzip_copy() {  # gzip_copy <source dir> <dest dir> [multi]
  local src=$1 dst=$2 f
  rm -rf "$dst"
  mkdir -p "$dst"
  cp "$src/tagInfo.txt" "$dst/"
  for f in "$src"/*.tags.tsv; do
    if [ "${3:-}" = multi ]; then
      # Two gzip members per file, which zlib reads as one stream.
      local n
      n=$(( $(wc -l < "$f") / 2 + 1 ))
      head -n "$n" "$f" | gzip -n > "$dst/$(basename "$f").gz"
      tail -n +"$((n + 1))" "$f" | gzip -n >> "$dst/$(basename "$f").gz"
    else
      gzip -n -c "$f" > "$dst/$(basename "$f").gz"
    fi
  done
}
case " $SETS " in *" gzip "*)
  GZ="$OUT/gzip"
  for spec in "$UPDATED/DS_csrna2:" "$UPDATED/hen2_input1:multi" \
      "$SYNTH/condA_csrna1:" "$EDGE/unsorted:multi"; do
    src=${spec%:*}
    [ -f "$src/tagInfo.txt" ] || continue
    gzip_copy "$src" "$GZ/$(basename "$src")" "${spec##*:}"
    for args in "${GRID[@]}" ${EXTRA[@]+"${EXTRA[@]}"}; do
      printf '%s\t%s\t%s\t%s\n' gzip "$GZ/$(basename "$src")" "$args" "$src" >> "$JOBLIST"
    done
  done
  ;;
esac

NJOBS=$(wc -l < "$JOBLIST" | tr -d ' ')
echo "Running $NJOBS comparisons with $JOBS parallel jobs"

export CSRNATSS FINDPEAKS OUT RESULTS JOBLIST
run_one() {  # run_one <line number in JOBLIST>
  local job label td args id ref new cpu
  # csrnatss runs with 1, 2, 4 or 8 threads in turn (HOMER has no -cpu).
  cpu=$(( 1 << ($1 % 4) ))
  job=$(sed -n "$1p" "$JOBLIST")
  set -- "$job"
  local reftd skip='^# cmd = '
  label=$(printf '%s' "$1" | cut -f1)
  td=$(printf '%s' "$1" | cut -f2)
  args=$(printf '%s' "$1" | cut -f3)
  # An optional fourth field names a different directory for HOMER (the
  # uncompressed original of a gzipped copy); the paths then differ too.
  reftd=$(printf '%s' "$1" | cut -f4)
  if [ -z "$reftd" ]; then
    reftd=$td
  else
    skip='^# cmd = \|^# tag directory = '
  fi
  id="$label.$(basename "$td").$(printf '%s' "$args" | tr -c 'A-Za-z0-9.\n' '_')"
  ref="$OUT/$id.homer.txt"
  new="$OUT/$id.csrnatss.txt"
  # shellcheck disable=SC2086
  "$FINDPEAKS" "$reftd" -style tss $args > "$ref" 2> "$ref.log"
  # shellcheck disable=SC2086
  "$CSRNATSS" findpeaks "$td" -style tss -homerCompat -cpu $cpu $args > "$new" 2> "$new.log"
  local rc=$?
  # Only the "# cmd =" line may differ (it names the program).
  if [ $rc -eq 0 ] && cmp -s <(grep -v "$skip" "$ref") <(grep -v "$skip" "$new"); then
    printf 'PASS\t%s\t%s\t%s\t%s\n' "$label" "$(basename "$td")" "$args" \
      "$(grep -vc '^#' "$new")" >> "$RESULTS"
    rm -f "$ref" "$new" "$ref.log" "$new.log"
  else
    printf 'FAIL\t%s\t%s\t%s\t%s\n' "$label" "$(basename "$td")" "$args" \
      "$id" >> "$RESULTS"
  fi
}
export -f run_one

# Jobs are passed by number: macOS xargs limits -I replacements to 255 bytes.
seq 1 "$NJOBS" | xargs -P "$JOBS" -I{} bash -c 'run_one "$1"' _ {}

npass=$(grep -c '^PASS' "$RESULTS" || true)
nfail=$(grep -c '^FAIL' "$RESULTS" || true)
nmissing=$((NJOBS - npass - nfail))
echo
echo "Per set (comparisons passed / run):"
for label in updated bam2td synthetic edge gzip; do
  t=$(awk -F'\t' -v l="$label" '$2==l' "$RESULTS" | wc -l | tr -d ' ')
  p=$(awk -F'\t' -v l="$label" '$1=="PASS" && $2==l' "$RESULTS" | wc -l | tr -d ' ')
  [ "$t" -gt 0 ] && echo "  $label: $p / $t"
done
echo
echo "$npass passed, $nfail failed (details in $RESULTS)"
if [ "$nmissing" -ne 0 ]; then
  echo "$nmissing comparisons did not report a result" >&2
  exit 1
fi
if [ "$nfail" -gt 0 ]; then
  echo "Failures (outputs kept in $OUT):"
  grep '^FAIL' "$RESULTS" | cut -f2-5
  exit 1
fi
exit 0
