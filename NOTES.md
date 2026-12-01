# Notes on reproducing HOMER

Details behind csrnatss' exact agreement with HOMER, for anyone changing the code.
The source files cite the HOMER functions each part reproduces. Everything under
[Exactness](#exactness) describes `-homerCompat`; the default mode differs as
described first.

## Default mode

Without `-homerCompat`, csrnatss fixes the HOMER bugs and nondeterminism below, and
uses `-minDist 50` and the core read filters by default (see
[Sensitive tier and read filters](#sensitive-tier-and-read-filters)). The windows,
sizes, thresholds and input filter are HOMER's. Each fix has a switch in `src/compat.h`, and for testing the variable
`CSRNATSS_FIXES` (a comma-separated list of the names below, `all` or `none`) turns
on a subset. `tests/run_default.sh` shows each one on a small hand-made case.

The effect was measured with the pipeline's settings and `-gtf` on four
Arabidopsis csRNA/input pairs (TAIR10, Araport11) and six shoot pairs (TAIR12),
18,000 to 55,000 clusters each, every fix after `ties` measured on top of it:

- **`ties`**: HOMER sorts candidate positions by height with `qsort()` and a
  comparator on the height alone, so equally high candidates, which are common,
  are ordered by the C library, and HOMER's calls differ between platforms. Later
  sorts tie on identical coordinates and take their order from HOMER's hash
  tables. By default every sort breaks ties on position, then strand, then
  record or ID, and tag records are always sorted and merged (HOMER keeps a file
  that is already in order as it is and compares read lengths as `char`), so
  output depends neither on the C library nor on record order. Effect: about
  0.2% of clusters added or removed (they move to the other of two tied
  positions), 0.5 to 1.5% of rows with other changes, mostly near the moved
  clusters, and one learned threshold changed (hen2 shoot 1, -0.29 to -0.25).
- **`cobound`**: in the false-positive filter, `mergePeaks -cobound 1 -d 400`
  resizes the regions to 400 bp and then scans arrays that are no longer sorted
  by start, so it misses some overlaps. By default the arrays are sorted again.
  Effect: 0.1 to 0.3% fewer false positives; no threshold change except hen2
  shoot 1 (-0.25 to -0.48, 282 more valid clusters), whose CDF difference has a
  flat maximum.
- **`rounding`**: the log2 ratios, the bidirectional test and the read threshold
  of the threshold sets use counts that getPeakTags and annotatePeaks.pl have
  printed to two decimals twice. By default they use the unrounded normalized
  counts; the printed counts do not change. Effect: the trailing digits of every
  ratio, thresholds changed in the third or fourth decimal, 0 to 99 clusters per
  library no longer valid.
- **`negstart`**: bed2pos.pl drops regions that start before position 0, so
  clusters near a chromosome start get `na` antisense columns and annotated TSSs
  within 2 kb of a chromosome start drop out of the TSS regions. By default they
  are kept with their coordinates (clamping the start would move the centres the
  regions are resized around; there are no reads before position 1 to count).
  Effect: 3 to 6 clusters per TAIR10 library, none in the TAIR12 shoot panel.
- **`sequence`**: the frequency file counts only 2000 of the 2001 positions of
  each window (its last row is always zero), homerTools extract shifts a window
  that starts before the chromosome, and the CR of CRLF FASTA files is read as
  N. By default every position is counted, positions outside the chromosome are
  N, and white space in sequence lines is ignored. Effect: the frequency file
  only.
- **`report`**: findcsRNATSS.pl dies dividing by zero when `-pseudoCount` is 0
  and a count is zero, and when no cluster is valid it dies halfway through
  `stats.txt`. By default `-pseudoCount` must be greater than 0, and a run
  without valid clusters writes the full report with NA. Frequencies with
  nothing counted are NA. Effect: none on these libraries.
- **`edges`**: getPeakTags and the centring step stop scanning windows at the
  first one starting at a read's position, so when several identical windows
  start there only one gets the read. By default all do. Effect: at most one
  cluster per library directly; through duplicate annotated regions the hen2
  shoot 1 threshold moves again (-0.25 to -0.44, 253 more valid clusters).
- **`genes`**: annotatePeaks.pl stores a new accession under the gene ID instead
  of the accession, wiping that gene's name and type in the "Closest TSS"
  columns, in Perl hash order. Effect: the type column of about 110 to 180
  Araport11 rows.
- **`header`**: findPeaks' header line for the tag threshold sits in a branch that
  tests the Poisson mode twice and never runs. By default `findpeaks` prints it.
- **`rnaopts`**: findcsRNATSS.pl reads `-rnaseqStrand` but never uses it, and
  `-noFilterRNA` sets its flag to 0, so neither does anything. By default
  `-rnaseqStrand -` counts RNA-seq reads on the strand opposite each window
  (for libraries whose reads are antisense to the RNA) and `both` counts both
  strands, and `-noFilterRNA` skips the RNA-seq filter and says so in
  `stats.txt`, which reports the learned threshold all the same. Effect: none
  unless the options are given; on hen2 shoot 1, `-noFilterRNA` makes 384 more
  clusters valid (42,650 to 43,034).
- **`dups`**: centring can move two of findPeaks' clusters onto the same
  coordinates, and HOMER reports both (the same cluster ID twice in `tss.txt`,
  counted twice among the valid clusters). By default only the one with the
  higher findPeaks score is kept. Effect: none at `-minDist 200` on col0 shoot 1,
  0.2% of rows at `-minDist 100` and 6 to 14% at `-minDist 50`.

With `-rna` (the same six shoot pairs with total RNA-seq from the same tissue,
genotype and replicate), the earlier fixes reach the RNA-seq filter only through
its learned threshold, whose CDF difference has flat maxima as well: `cobound`
moves it for col0 shoot 1 (0.59 to 0.79, 254 clusters changing their over-RNA
status), `rounding` for col0 shoot 1 (0.59 to 0.79, 240) and rrp4 shoot 1 (0.41
to 0.39, 23) and elsewhere in the fourth decimal, and `edges` for col0 shoot 2
(0.83 to 0.96, 142) and hen2 shoot 1 (0.37 to 0.18, 120). Together they change
the over-RNA status of 0 to 239 clusters per library (at most 0.5%). No RNA-seq
count changes, because no TAIR12 cluster lies close enough to a chromosome start
for `negstart` to apply.

Altogether, relative to `-homerCompat`, default mode adds about 0.2% of clusters
and removes as many, changes other columns of 0.5 to 1.8% of rows beyond the ratio
digits, and moves the learned threshold by at most 0.012, except for hen2 shoot 1
(-0.29 to -0.48, 236 clusters more and 20 fewer valid), where several fixes move
it along a flat maximum.

Left as HOMER has them, because changing them would change the method rather than
fix a bug:

- The tag threshold is applied as `height >= threshold - 0.1`, the focus ratio's
  denominator starts at 1, and peaks can end up closer than `-minDist` because the
  masking scan stops at the first tag beyond the distance.
- A tag record's window sum in findPeaks counts only the records after it, so
  later records at the same position get smaller sums than the first; the first
  is always the candidate that counts.
- Single exons with `-includeSingleExons` enter the false-positive set only under
  a renamed copy that is never counted.
- Single precision in findPeaks, and the floating point contraction the compiler
  applies, which can change the last digits between compilers.
- With `-rna`, the RNA-seq CDF scan counts an exon ratio equal to a TSS ratio
  as above it while the input scan does not, and windows of different sizes
  are compared (csRNA in 150 bp against RNA-seq in the 141 bp `-rnaRegion`).

## Sensitive tier and read filters

These options exist only in the default mode. They come from a sensitivity study
on the six TAIR12 shoot libraries, which asked how far the clustering can be
relaxed and which read features of a cluster tell genuine initiation from noise.

Two defaults differ from findcsRNATSS.pl's: clusters may be 50 bp apart
(`-minDist 50` rather than twice `-size`), which splits broad promoters into
their initiation sites at almost no cost in precision, and every cluster passes
the core read filters below (a median read length above 24 nt and no spike).
With `-homerCompat` neither applies and the new options are refused; HOMER's own
options (`-size`, `-L`, `-minDist` and so on) work the same in both modes.

`-sensitive` clusters the reads a second time, with `-L 0` unless
`-sensitiveL`, `-sensitiveLP`, `-sensitiveNtagThreshold` or `-sensitiveMinDist`
say otherwise (each defaults to the core setting). The core clusters and the
sensitive clusters are both quantified and reported, with a `Tier` column
(`core` or `sensitive`) in `tss.txt` and `alltss.txt`; a sensitive cluster with
the same coordinates as a core one is reported once, since it is the same cluster
(with the same `-minDist`, `-L` only removes clusters, so every core cluster is
also a sensitive one), as core, or with `-tierOverlap sensitive` as sensitive
and judged by the sensitive filters. Each tier has its own read filters, and where a valid core
cluster and a valid sensitive cluster overlap on the same strand,
`-tierOverlap` keeps the core one (`core`, the default, so that the sensitive
tier only adds loci), the sensitive one (`sensitive`) or both (`both`). A
dropped cluster's status is `overlapsCore` or `overlapsSensitive`.

The input and RNA-seq thresholds are learned from annotated TSSs and exons, but
findcsRNATSS.pl leaves out of the false-positive set the exons that lie
antisense of a cluster, so more clusters can move them (on hen2 shoot 1,
-0.483 at `-L 2`, -0.503 at `-L 0 -minDist 50` and -0.608 with
`-ntagThreshold 1` as well). With `-sensitive` they are learned with the core
clusters alone, so the core calls are exactly those of a run without the tier
and the sensitive clusters face the same thresholds. In `stats.txt` each read
filter's count is of the clusters it removed first, a cluster failing several
counting under the first.

The read filters use the features of `shape.txt` (computed even with
`-noShape`) and add to a cluster's status, like `-overInput`, the name of each
one it fails. "none" or "no" turns one off:

| filter | core | sensitive | status |
|---|---|---|---|
| `-coreMinYRFrac`, `-sensitiveMinYRFrac` | none | 0.5 | `-YRFrac` |
| `-coreMinMedianLength`, `-sensitiveMinMedianLength` | 24 | 24 | `-readLength` |
| `-coreFilterSpikes`, `-sensitiveFilterSpikes` | yes | yes | `-spike` |

YRFrac is the fraction of reads whose 5' end has a pyrimidine at -1 and a purine
at +1, and needs a genome; a spike is a cluster with at least 10 reads, 90% of
them at one position and YRFrac below 0.5, and is not detected without a
genome. A feature that is NA (no read lengths in the tag directory, for
instance) passes.

On col0 shoot 1 (`-size 100 -ntagThreshold 3 -L 2 -noFilterRNA`, the input
threshold learned with `-gtf`), the core filters removed 124 of 39,135 valid
core clusters, and `-sensitive` added 8,931 valid sensitive clusters after
dropping 1,040 that overlapped a valid core cluster. The study's reasons for the
filters and their defaults:

- YRFrac separated likely true from exon-interior calls among the clusters that
  relaxation adds (depth-matched AUC 0.83), and the cutoff learned on each
  library fell between 0.55 and 0.65. Among core clusters a low YRFrac does not
  mark noise: `YRFrac > 0.5` would remove 5 to 8% of them, and those look as
  genuine as the rest (about 61% at annotated TSSs, 75 to 89% reproduced in the
  other replicate, with more reads than the clusters kept), so the core tier has
  no YRFrac filter by default.
- The read-length floor removes 21 to 24 nt small RNAs, which make up most calls
  in input libraries. Among the added clusters it removed 57 to 78% of the
  input-like loci YRFrac leaves, for 0.1 to 0.4% of added annotated-TSS loci,
  and among core clusters it removes a few dozen per library, mostly away from
  annotated TSSs.
- Concentration at one or two bases alone is not a filter: such clusters sat on
  a YR initiator 98% of the time and looked like sharp initiation, but the few
  without one (about 11 per library) were 3% at annotated TSSs and 2%
  RNA-supported.
- Against a plain run (both with `-minDist 50` and the core filters), `-sensitive`
  found 16 to 24% more reproducible TSS loci (beyond chance; 21% on average) and
  about 8,000 new loci per library more than 500 bp from a plain-run call, 68% of
  them reproduced in the other replicate; its clusters were 4.7 to 7.2% in exon
  interiors against 2.8 to 3.4% of core clusters. With
  `-sensitiveNtagThreshold 1` as well, only about 60% of the new loci reproduced,
  so that suits decay mutants and cross-replicate consensus sets better than
  reference sets.

`-L 0` turns findPeaks' local filter off entirely, the Poisson test (`-LP`)
included, while a positive `-L` up to 1e-6 skips the fold test and keeps the
Poisson test, as in HOMER. `-LP` and `-localSize` are findPeaks' options, which
findcsRNATSS.pl does not pass on; the default mode refuses them (and
`-sensitiveLP`) where the local filter is off, so they cannot appear to have
been used. It also refuses a `-minDist` below 1, which findPeaks would replace
with twice `-size`, and filter values that are not numbers.

## Exactness

For `findpeaks`, every data row is identical to HOMER's, and so is every `#`
header line except `# cmd = ...`, which records the command line and therefore
names a different program. The tag directory line prints the path as given, as
HOMER does.

For `call`, the files have the same rows and columns as `findcsRNATSS.pl`'s,
byte for byte, but the rows of `tss.txt` and `alltss.txt` come in a different
order: HOMER writes them in Perl's hash order, which changes from run to run,
while csrnatss uses the order of the findPeaks output. With `-gtf`, five
descriptive columns are the exception: "Closest TSS Symbol", "distance",
"transcript", "gene" and "type" name the nearest annotated TSS, and when
several transcripts (or genes) share that position, or lie at the same
distance, HOMER picks one in Perl hash order, which differs between runs.
csrnatss picks one deterministically (the closest TSS before the cluster
wins a tie with one after it, as in HOMER, and among TSSs at the same
position the one with the smallest ID is used before the cluster and the
largest after), so these columns can differ from a given HOMER run where
HOMER itself is not reproducible. Only the distance feeds anything else (the
promoter-distal call and its statistic), and only through its absolute
value, which is the same for every tied choice. `stats.txt` differs
only in the `cmd =` line and in the "Random number used" line, where HOMER
reports the random number behind its temporary file names; csrnatss uses no
temporary files and prints a number derived from its command line, so that
repeated runs give identical files.

Getting there required reproducing a few things beyond the algorithm itself,
which are worth knowing about because they also explain some of HOMER's
behaviour.

- **Ties in `qsort()`.** HOMER ranks candidate peak positions by their tag
  count with the C library's `qsort()` and a comparator that looks at the
  count only. Positions with equal counts are common, and the order `qsort()`
  leaves them in decides which of them becomes a peak, which gets masked, and
  how peaks are numbered. `qsort()` is not stable and its tie order differs
  between C libraries, so **HOMER itself gives different results on macOS and
  on Linux**. On the Arabidopsis test libraries, replacing macOS's `qsort()`
  by a stable sort renumbers almost every peak and changes about 1% of them
  (176 of 18,717 rows for one library). csrnatss calls the platform's
  `qsort()` with arrays of the same layout and order as HOMER, so it matches
  the HOMER binary built on the same platform. It has been verified on macOS
  (arm64) only.
- **Hashtable order.** Several later sorts can also tie, and their input
  order is the iteration order of HOMER's string hash tables, which depends on
  the peak names' hashes and the table sizes. csrnatss computes that order
  instead of building the tables. It matters in practice when `-minDist` is
  smaller than the peak size, because HOMER's tag counting gives a read to
  only the first of two same-strand peaks whose windows start at the same
  position.
- **Single precision.** Peak heights, normalized counts, thresholds, the
  tags-per-bp and expected-tags-per-peak figures, the focus ratio and HOMER's
  log-factorial are all `float` in HOMER, and they are kept as `float` here.
- **Reading tag files.** A `tags.tsv` file whose positions never decrease is
  used as it is, duplicate records included; otherwise, and always for
  paired-end directories, records are sorted and merged as HOMER does
  (including its comparison of read lengths after truncation to `char`).
  Fields are parsed with `sscanf()` semantics, so a malformed field keeps the
  previous line's value as in HOMER.

Some HOMER behaviour that is reproduced deliberately, and might look odd in the
output: the tag threshold is applied as `height >= threshold - 0.1`; no
threshold line appears in the header in this mode because HOMER's branch for it
can never run; `# tags per bp` is not halved for strand-separate peak finding
while `# expected tags per peak` uses half the peak size; and the focus ratio's
denominator starts at 1.

For `call`, the remaining details come from the Perl scripts and the HOMER
programs that `findcsRNATSS.pl` runs, and were reproduced the same way:

- **Coordinates.** Regions are resized with `adjustPeakFile.pl`'s arithmetic
  (sizes are inclusive, so `-size 150` gives 151 bp, and centres round up on
  the minus strand). An antisense region that starts before position 0 is
  silently dropped by `bed2pos.pl`, and its cluster then reports `na` for the
  four antisense columns.
- **Counting.** `getPeakTags` counts reads with the same `ChrPeaks` code as
  findPeaks, including the tie behaviour described above, and sorts each
  chromosome's regions three times before counting; csrnatss repeats those
  sorts on the same arrays. Counts are printed with two decimals, multiplied
  by 1e7 over the library's total from `tagInfo.txt` (the second line, as
  `HomerConfig::readTagInfo` reads it) and printed with two decimals again.
- **Perl arithmetic.** Ratios are computed from the printed two-decimal
  strings and printed with Perl's `%.15g`. Where Perl would die, csrnatss
  stops in the same place: with `-pseudoCount 0` and a zero count the log2
  ratio divides by zero, and no output is written (exit status 25, which is
  what Perl's `die` returns there); when no cluster is valid, the report
  divides by zero after its first block, so `stats.txt` ends after "total over
  both" and no frequency file is written (exit status 255). Both are HOMER's
  behaviour, reproduced rather than fixed.
- **Sequences.** `homerTools extract` pads a region starting before the
  chromosome with N but still copies the full region length after it, and
  keeps a carriage return of CRLF FASTA files as an N; `homerTools freq`
  counts 2000 positions while `annotatePeaks.pl` prints 2001 bins, so the
  last row is all zeros. If no sequence can be extracted at all (the FASTA
  lacks the libraries' chromosomes), `homerTools freq` crashes and the file
  has positions only; csrnatss writes the same.

With `-gtf`, the details that decide the result are reproduced as well:

- **`parseGTF.pl`** uses only `exon` features, sorts them by chromosome, gene
  ID, transcript ID and coordinates, takes each transcript's TSS from its
  exon span, renames a transcript ID that reappears elsewhere to
  `<id>-HOMER<n>`, and numbers exons 5' to 3' as "exon (<id>, exon N of n)".
  The script then splits the exons with `egrep` on those names.
- **`mergePeaks -cobound 1 -d 400`** resizes every region to 400 bp around
  its midpoint without re-sorting, and then tests literal overlaps, because
  `getCoBoundPeaks` always passes a distance of -1 to
  `getOverlappingPeaks`. Its scan assumes the arrays are sorted by start and
  skips regions for good with a 1 bp margin, so after resizing it misses
  some overlaps; those false positives then stay in the threshold set, and
  csrnatss misses the same ones. The first name in each overlap list comes
  from a `qsort` in `PeakMapping::calculateCoverage`, which decides the "gene
  associated with annotation" and the splice donor columns.
- **`getPeakTags -center`** keeps each region's length, leaves regions
  without reads where they are, and prints them in `PeakLibrary::print`
  order (HOMER's hash table order, then position), which later steps depend
  on.
- **Comparisons with the threshold** use the computed number, not its
  printed form: a cluster whose ratio equals the threshold is not valid.
- **The descriptive gene columns** follow `annotatePeaks.pl`'s use of
  `parseGTF.pl anntable`, including a bug that replaces a gene's record
  when an accession (such as Araport11's `-Protein` IDs) differs from the
  gene ID, which is why the type can be empty or `NA`; HOMER applies it in
  hash order and csrnatss in file order.

With `-rna`, the RNA-seq directory is the third directory of every
`annotatePeaks.pl -d` call, counted like the others on the cluster's strand
and normalized to its own total:

- **Four windows.** The 150 bp window gives the first RNAseq value and its
  ratio; the `-rnaRegion` window just upstream then replaces both, and the
  `-senseRegion` window gives stableRNA and its ratio, which divides RNA by
  the csRNA count of that same window (not the 150 bp one). The antisense
  window gives rev-RNA, which decides the second letter of the regulatory
  element code. When `bed2pos.pl` drops one of these windows (it starts
  before position 0), the earlier values stay: RNAseq keeps the 150 bp count,
  stableRNA too, and the stable ratio is left empty.
- **The RNA-seq threshold** is learned like the input one, from the same true
  and false positive regions (RNA counted upstream of them, falling back to
  the 150 bp window as above), but its CDF scan counts an exon ratio equal
  to a TSS ratio, within 1e-7, as above it where the input scan does not. It
  is written to `rnaDistribution.txt`, capped by `-maxRNALog2Fold`, and
  replaced by `-defaultLog2Fold` when none is learned, as for input. A region
  missing from the 150 bp output but present upstream enters with a csRNA
  count of 0 (Perl reads its `na` as 0).
- **Options HOMER reads but ignores**: `-rnaseqStrand` is never used, and
  `-noFilterRNA` sets its flag to 0, so the code that would skip the RNA-seq
  filter never runs; `-minDistDiff` only changes a warning on stderr.

### Shape metrics and read features

`csrnatss shape` and `<prefix>.shape.txt` of `call` reproduce the TSS shape
of the user's tssUtils R package (`tssShape()` with `calcPctiles()`,
`shannonEntropy()` and `simpsonDiversity()`, and `aggregateTSSShape()`) from
5' ends in a tag directory instead of a bigWig. A region's scores are the
summed tag counts at each position on its strand (single precision, as HOMER
stores them).

- **maxPos and maxScore**: the highest score, the first one in ascending
  coordinate on either strand (`which.max`).
- **shannon and simpson**: over the scores of at least `minScore` (0.5),
  `p = score / sum`, `-sum(p log p)` and `1 - sum(p^2)`, summed in ascending
  order without fused multiply-adds as R does; NA if no score passes, and 0
  (not -0) for a single position.
- **pct<q>**: the first position, ascending on both strands, where the running
  sum over every score (`minScore` does not apply) divided by the total reaches
  q; with 1e-99 the first position with signal. NA without signal.
- **-scale** gives the scores the pipeline's bigWigs hold: the 5' end sums as
  `tags_to_bedgraph.sh` prints them (two decimals, only above 0.05), times the
  library's `mult.per.million`, rounded to single precision by `export.bw`.
  The pipeline's small-RNA masking only removes signal outside same-strand
  TSS regions, so it cannot change the metrics of those regions.
- **Thick BEDs** follow `run_annotation.R`: per library `qA_qB` spans the 1e-99
  to the 1 percentile with thick from the A/10 to the B/10 percentile, `qA`
  is one base, both only where the library has signal (and with `-cpm` a value
  of at least `-minCPM`); `max` takes maxPos from the library with the highest
  maxScore (the first such), `median` the median maxPos rounded half to even;
  BED8 with both starts 0-based, as rtracklayer's `export.bed` writes them.

On the six TAIR12 shoot libraries with the project's `tss.final.bed` and
`norm_factors.txt`, all 22 thick BED files (18 per library and the four
cross-library ones) are byte-identical to the project's, and every maxPos,
maxScore, entropy, diversity and percentile of hen2 shoot 1 equals tssUtils'
own result on the project's bigWigs to 17 significant digits (57,214 regions).

The read features in `shape.txt` use the raw counts of the same reads and are
report-only (no cluster is filtered on them yet). NA where undefined: without
reads, without a genome (`-genome`) for the initiator columns, or without read
lengths for the length columns.

- **reads, positions**: summed counts, and the number of distinct 5' ends.
- **topPositionFrac**: the share of the reads at the position with the most.
- **initiatorM1, initiatorP1**: bases at -1 and +1 of maxPos in the region's
  direction (+1 is maxPos itself; complemented on the - strand).
- **YRFrac, purineP1Frac**: the share of the reads whose 5' end has C/T at -1
  and A/G at +1, and the share with A/G at +1.
- **medianLength**: median read length of the reads (the mean of the two
  middle lengths when the cumulative count reaches exactly half).
- **topLengthFrac, top2LengthFrac, sRNAFrac**: the share of the reads in the
  commonest length, the two commonest, and the small-RNA set (`-srnaSizes`,
  21-24).
- **fragmentsPerRead, singletonFragmentFrac**: distinct (position, strand,
  length) fragments per read, and the share of fragments with a count of
  exactly 1.
- **dispersionRatio, periodicRatio** (`call` only): findPeaks' columns.

`call` computes them in its csRNA counting pass, before validity is decided,
so that they can later serve as filters. It writes `shape.txt` by default and
with `-homerCompat` only when `-shape` is given; `-noShape` skips it.

### Threads

With `-cpu <n>`, both commands work on up to n chromosomes at a time with POSIX
threads: the clustering, the window counts for csRNA, input, RNA-seq and
antisense, the centring and counting of the annotation regions, and in default
mode the sequence extraction for the frequency file. Each chromosome writes only its own
results, and whatever combines chromosomes (the tag totals, the peak list, the
genome-wide sorts, the threshold and the report) runs afterwards in the serial
code's order, so the files are identical for every n in both modes, apart from
the `cmd =` line of `stats.txt`, which records the command (the "Random number
used" ignores `-cpu`). The frequency counts are sums of whole numbers, which are
exact in any order. Progress messages on stderr may come in a different order.

Some parts stay serial: reading the GTF and building the annotation regions,
the `mergePeaks` overlaps, the threshold choice and the splice donor extraction
(a few bases per exon, with results that depend on their order). With
`-homerCompat` the frequency file is extracted serially too, since it
reproduces the line-by-line reader of `homerTools extract` with its quirks
rather than reading whole chromosomes. Each thread holds one chromosome's tags
or sequence at a time, so memory grows with n but not with the genome size.

### Compressed output

With `-z` or `-gzip`, `call`, `findpeaks` and `shape` gzip every file they
write, appending `.gz` to its name (`findpeaks` compresses stdout, or writes
the `-o` file as named; `-o auto` gives `tsr.txt.gz`). The content is that of
the uncompressed file in either mode; only the `cmd =` lines record the
option, which the "Random number used" ignores, like `-cpu`. Each file is
compressed with zlib behind a fixed gzip header (no name, time 0, Unix as the
system), so repeated runs give identical bytes.

### Compressed tag directories

Unlike HOMER, csrnatss also reads tag directories whose chromosome files are
gzip-compressed (`<chr>.tags.tsv.gz`, single or multiple gzip members), and
the results are byte-identical to those on the uncompressed directory. A
directory may mix compressed and plain chromosome files, but holding both
versions of the same chromosome is an error, as is a corrupt or truncated
gzip file.

### Tag directory metadata

findPeaks reads `tagInfo.txt` for the total tag count (the `genome=` line),
which sets the `-ntagThreshold` scaling, the normalization and the header
totals, and for `gsizeEstimate`, which replaces the default genome size of 2e9
when smaller. The fragment length and peak size estimates are read but
overridden by `-style tss`. Tag directories made by bam2td alone and the same
directories after `makeTagDirectory -update` therefore give identical results,
since they only differ in fields that do not matter here.

### Not supported (yet)

- In `call`, `-gtf` and `-rna` are supported, and these are not:
  - The metagene profile. `-metagene` is accepted without `-gtf`, where HOMER
    ignores it too, and refused with `-gtf` (`makeMetaGeneProfile.pl` is not
    ported).
  - HOMER genome names such as `tair10`; give a FASTA and a GTF instead.
  - Gzip-compressed GTFs, which HOMER reads as plain text and finds nothing
    in; csrnatss stops with an error.
  - FASTA genomes given as a directory, and FASTA paths ending in `r`, which
    `annotatePeaks.pl` reads as its request for a masked genome and then
    fails on.
- In `findpeaks`: HOMER's FDR and Poisson threshold modes (`-fdr`, `-poisson`,
  or no threshold option), input directories (`-i`), clonal filtering (`-C`)
  and the other peak styles.
- Tag directories stored as a single `genome.tags.tsv` file
  (`singleTagFile=true`) or holding methylation data (`mC=true`); both are
  rejected with an error.
- The progress messages on stderr follow HOMER's loosely and are not meant to
  be identical.
