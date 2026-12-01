# Notes

How csrnatss relates to HOMER, for anyone changing the code. The source files cite the
HOMER functions each part reproduces. `-homerCompat` reproduces findPeaks and
findcsRNATSS.pl exactly; the default mode fixes their bugs and adds the options below.

## Default mode

Each fix has a switch in `src/compat.h`; `CSRNATSS_FIXES` (a comma-separated list of
the names, `all` or `none`) turns on a subset for testing, and `tests/run_default.sh`
shows each one on a hand-made case.

- **`ties`**: HOMER sorts tied candidates with `qsort()` and its hash tables, so its
  calls depend on the C library. Every sort here breaks ties on position, strand and
  ID, and tag records are always sorted and merged. About 0.2% of clusters change.
- **`cobound`**: `mergePeaks -cobound 1 -d 400` scans arrays no longer sorted after
  resizing and misses overlaps; they are re-sorted.
- **`rounding`**: ratios and thresholds use unrounded normalized counts rather than
  the printed two-decimal ones.
- **`negstart`**: regions starting before the chromosome are kept rather than dropped
  by bed2pos.pl.
- **`sequence`**: the frequency file counts all 2001 positions, pads with N outside
  the chromosome and ignores CRs.
- **`report`**: `-pseudoCount` must be positive, and a run without valid clusters
  writes a complete report with NA, where findcsRNATSS.pl dies.
- **`edges`**: a read starting several identical windows counts in all of them.
- **`genes`**: annotatePeaks.pl's gene table without the bug that wipes a gene's
  name and type.
- **`header`**: findpeaks prints the tag threshold line HOMER never reaches.
- **`rnaopts`**: `-noFilterRNA` and `-rnaseqStrand` do what their help says.
- **`dups`**: clusters centred onto the same coordinates are reported once (6 to 14%
  of rows at `-minDist 50`).
- **`gtfgz`**: gzipped GTFs are read; HOMER finds no features in one, and
  `-homerCompat` refuses it.

Together, on Arabidopsis libraries at the pipeline's settings, the fixes add and
remove about 0.2% of clusters and move the learned threshold by at most 0.012, except
where its CDF difference has a flat maximum (hen2 shoot 1: -0.29 to -0.48).

Left as HOMER has them, since changing them would change the method: the tag threshold
is applied as `height >= threshold - 0.1`; the focus ratio's denominator starts at 1;
peaks can end up closer than `-minDist`; single exons with `-includeSingleExons` never
reach the false-positive set; findPeaks works in single precision; and with `-rna` the
RNA-seq CDF scan treats ties differently from the input scan.

## Sensitive tier and read filters

Default mode only, from a sensitivity study on six TAIR12 shoot libraries.

Two defaults differ from findcsRNATSS.pl: `-minDist 50` (rather than twice `-size`),
which separates the initiation sites of broad promoters, and the core read filters
below. HOMER's own options work the same in both modes; the new ones are refused with
`-homerCompat`.

`-sensitive` clusters the reads a second time with `-L 0` (or `-sensitiveL`,
`-sensitiveLP`, `-sensitiveNtagThreshold`, `-sensitiveMinDist`) and reports both sets
with a `Tier` column. A cluster both runs found is reported once, as core (as
sensitive with `-tierOverlap sensitive`). Where a valid core and a valid sensitive
cluster overlap, `-tierOverlap` keeps the core one (default), the sensitive one or both;
a dropped cluster's status is `overlapsCore` or `overlapsSensitive`.

The input and RNA-seq thresholds come from annotated TSSs and exons, but
findcsRNATSS.pl drops exons antisense of any cluster from the false-positive set, so
more clusters can lower them. With `-sensitive` they are learned from the core
clusters alone: core calls are those of a plain run, and sensitive clusters face the
same thresholds.

Read filters, which add their name to a failing cluster's status ("none" or "no"
turns one off; a feature that is NA passes):

| filter | core | sensitive | status |
|---|---|---|---|
| `-coreMinYRFrac`, `-sensitiveMinYRFrac` | none | 0.5 | `-YRFrac` |
| `-coreMinMedianLength`, `-sensitiveMinMedianLength` | 24 | 24 | `-readLength` |
| `-coreFilterSpikes`, `-sensitiveFilterSpikes` | yes | yes | `-spike` |

YRFrac is the share of reads whose 5' end has a pyrimidine at -1 and a purine at +1
(needs a genome). A spike has at least 10 reads, 90% at one position and YRFrac below
0.5. In the study, YRFrac separated true from exon-interior calls among the added
clusters (depth-matched AUC 0.83) but marks no noise among core ones; the length floor
removes 21 to 24 nt small RNAs; and concentration is a sign of noise only without an
initiator. Against a plain run, `-sensitive` found about 21% more reproducible TSS loci
and some 8,000 new loci per library, two thirds of them reproduced. `stats.txt` counts
each filtered cluster under the first filter it failed.

`-L 0` turns the local filter off, Poisson test (`-LP`) included; a positive `-L` up
to 1e-6 keeps only the Poisson test. The default mode refuses `-LP`, `-localSize` and
`-sensitiveLP` where the local filter is off, a `-minDist` below 1, and filter values
that are not numbers.

## Exactness

With `-homerCompat`, `findpeaks` output is identical to HOMER's apart from the
`# cmd =` line. `call` writes the same rows and columns as findcsRNATSS.pl, byte for
byte, in findPeaks order rather than Perl's hash order. The exceptions are the five
"Closest TSS" name columns, where HOMER picks among tied TSSs in hash order and
csrnatss deterministically, and the `cmd =` and "Random number used" lines of
`stats.txt` (csrnatss derives the number from the command line).

Reproducing HOMER needed more than the algorithm:

- **`qsort()` ties.** HOMER ranks candidates with `qsort()` on the count alone, so its
  output differs between C libraries (about 1% of peaks between macOS and Linux).
  csrnatss calls `qsort()` with arrays of HOMER's layout and order, so it matches the
  HOMER built on the same platform; verified on macOS (arm64) only.
- **Hash table order.** Later ties follow HOMER's string hash tables, whose iteration
  order csrnatss computes.
- **Single precision**, as HOMER's `float` heights, counts, thresholds and
  log-factorials.
- **Tag files.** A file whose positions never decrease is used as is; otherwise
  records are sorted and merged as HOMER does, read lengths compared as `char`, with
  `sscanf()` parsing.
- **Perl.** Ratios come from two-decimal strings printed with `%.15g`, regions are
  resized with adjustPeakFile.pl's inclusive arithmetic, bed2pos.pl drops regions
  before position 0, and where Perl would die csrnatss stops at the same place with
  the same exit status.
- **Sequences.** homerTools extract and freq, including the zero last row of the
  frequency file and CRs read as N.
- **`-gtf`.** parseGTF.pl's exon handling and transcript renaming, mergePeaks'
  missed overlaps, getPeakTags' centring, threshold comparisons on computed numbers
  (a ratio equal to the threshold is not valid), and annotatePeaks.pl's gene table
  bug, in file rather than hash order.
- **`-rna`.** Four windows (150 bp, `-rnaRegion`, `-senseRegion`, antisense) as
  findcsRNATSS.pl counts them, the RNA-seq threshold learned like the input one, and
  `-rnaseqStrand` and `-noFilterRNA` ignored as in HOMER.

## Shape metrics and read features

`csrnatss shape` and `call`'s `shape.txt` reproduce the user's tssUtils package
(`tssShape()`, `calcPctiles()`, `shannonEntropy()`, `simpsonDiversity()`,
`aggregateTSSShape()`) from a tag directory's 5' ends rather than a bigWig:

- **maxPos, maxScore**: the highest score, first in ascending coordinate.
- **shannon, simpson**: over scores of at least `-minScore` (0.5), summed in R's
  order; NA without a passing score, 0 for a single position.
- **pct<q>**: the first position where the cumulative share reaches q.
- **-scale / -normFactors**: scores as the pipeline's normalized bigWigs hold them.
- **Thick BEDs** (`-thick`): as `run_annotation.R` writes them; all 22 of the shoot
  project's are byte-identical.

The read features use raw counts: reads, positions, topPositionFrac, the initiator
bases and YRFrac and purineP1Frac (need `-genome`), medianLength, topLengthFrac,
top2LengthFrac, sRNAFrac (`-srnaSizes`, 21-24), fragmentsPerRead,
singletonFragmentFrac, and in `call` findPeaks' dispersion and periodic ratios. `call`
writes `shape.txt` by default and with `-homerCompat` only with `-shape`.

## Other behaviour

- **Threads.** `-cpu <n>` works on up to n chromosomes at a time; output is identical
  for every n. Reading the GTF, the mergePeaks overlaps and the threshold choice stay
  serial, and memory grows with n, not genome size.
- **Compressed output.** `-z` gzips every file with a fixed header, so repeated runs
  give identical bytes.
- **Compressed input.** Tag files may be gzipped (`<chr>.tags.tsv.gz`), and in the
  default mode the GTF too, with identical results.
- **tagInfo.txt.** Only the total tag count and `gsizeEstimate` matter, so bam2td's
  directories and those after `makeTagDirectory -update` give identical results.

## Not supported

- `call`: the metagene profile (`-metagene` with `-gtf`), HOMER genome names, FASTA
  directories, and FASTA paths ending in `r` (annotatePeaks.pl's masked-genome
  request).
- `findpeaks`: HOMER's FDR and Poisson threshold modes, input directories, clonal
  filtering and the other peak styles.
- Single-file (`singleTagFile=true`) and methylation tag directories.
- Progress messages on stderr follow HOMER's loosely.
