# Notes on reproducing HOMER

Details behind csrnatss' exact agreement with HOMER, for anyone changing the code.
The source files cite the HOMER functions each part reproduces.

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

- In `call`: HOMER genome names, RNA-seq (`-rna`), `-metagene` with `-gtf`
  (`makeMetaGeneProfile.pl`), gzip-compressed GTFs (HOMER reads them as
  plain text and finds nothing; csrnatss stops with an error), and FASTA
  genomes given as a directory. A FASTA path ending in `r` is refused,
  because `annotatePeaks.pl` reads a trailing `r` as its request for a
  masked genome and then fails.
- In `findpeaks`: HOMER's FDR and Poisson threshold modes (`-fdr`, `-poisson`,
  or no threshold option), input directories (`-i`), clonal filtering (`-C`)
  and the other peak styles.
- Tag directories stored as a single `genome.tags.tsv` file
  (`singleTagFile=true`) or holding methylation data (`mC=true`); both are
  rejected with an error.
- The progress messages on stderr follow HOMER's loosely and are not meant to
  be identical.
