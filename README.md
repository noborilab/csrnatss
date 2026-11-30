# csrnatss: HOMER's csRNA-seq TSS caller in C

csrnatss is a standalone C port of `findcsRNATSS.pl`, the transcription start
site (TSS) caller for capped small RNA sequencing (csRNA-seq) that ships with
[HOMER](http://homer.ucsd.edu/homer/) by Christopher Benner. The goal is
output identical to HOMER's, row for row and byte for byte, without needing a
HOMER installation, Perl, or HOMER's helper programs at run time.

The port is being written in stages. This version (0.3.0) has two commands:

- `csrnatss call` runs the whole of `findcsRNATSS.pl` with `-genome` omitted,
  `none` or a FASTA file, with or without gene annotation (`-gtf`) and with or
  without an input library, and writes the same `tss.txt`, `alltss.txt`,
  `stats.txt`, `inputDistribution.txt` and `tss.txt.freq.tsv` files.
- `csrnatss findpeaks` reproduces the clustering step that `findcsRNATSS.pl`
  delegates to HOMER's `findPeaks <dir> -style tss`.

HOMER's preconfigured genomes (such as `tair10`), RNA-seq (`-rna`) and
`-metagene` are not supported.

csrnatss is derived from HOMER's source code and, like HOMER, is free software
under the GNU General Public License version 3 or later (see `LICENSE` and
`AUTHORS`).

## Installation

Requires a C compiler (GCC or Clang), GNU Make and zlib (linked
dynamically).

```sh
cd csrnatss
make           # or `make release`
make test      # compare against HOMER (optional, see Testing below)
make install   # copy csrnatss to /usr/local/bin (optional, PREFIX=... to change)
```

To build against a zlib outside the default search paths, such as one in a
conda environment, pass its locations to make:

```sh
make CPPFLAGS=-I$CONDA_PREFIX/include LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
```

`make debug` builds with the address and undefined behaviour sanitizers.
Please do not add `-ffast-math` or change `-ffp-contract` when building,
because exact agreement with HOMER depends on the compiler's default floating
point behaviour, which is also how HOMER itself is compiled.

## Usage

### csrnatss call

```sh
csrnatss call <csRNA tag dir> -i <input tag dir> -o <prefix> -genome <genome.fa|none> \
    -size 100 -ntagThreshold 3 -pseudoCount 1.0 -defaultLog2Fold 1 -L 2
```

This takes the arguments of `findcsRNATSS.pl` and produces the same files.
On this path the script

1. calls TSS clusters with `findPeaks <csRNA dir> -style tss -L <L> -size
   <size> -ntagThreshold <n> [-minDist <d>]` (the `findpeaks` command below);
2. counts csRNA and input reads in 150 bp around each cluster (via
   `annotatePeaks.pl -size 150 -d ...`, i.e. `getPeakTags`), normalized to 10
   million reads, and computes the log2 ratio over input with the pseudo count;
3. counts reads on the opposite strand in the antisense region (`-500,100`
   relative to the cluster by default) for the bidirectional ratio;
4. calls a cluster valid when its log2 ratio over input exceeds
   `-defaultLog2Fold` (no input: every cluster is valid), and writes all
   clusters to `<prefix>.alltss.txt`, the valid ones to `<prefix>.tss.txt`,
   and a report to `<prefix>.stats.txt`;
5. with a FASTA genome, writes position-specific nucleotide and dinucleotide
   frequencies for 2 kb around the valid clusters to
   `<prefix>.tss.txt.freq.tsv` (`annotatePeaks.pl -size 2000 -hist 1 -di`).

Without `-gtf`, the columns that depend on gene annotation or RNA-seq hold
HOMER's placeholder values (`annotation` is `other`, the RNA columns are `na`,
the closest-TSS distance is `NA` so every cluster is "distal", and every
cluster is "unstable"), exactly as `findcsRNATSS.pl` writes them, and the
input threshold is `-defaultLog2Fold`.

With `-gtf <file>` (an uncompressed GTF, as HOMER cannot read gzip), csrnatss
also runs the script's annotation block. It derives annotated TSS, first,
other and single exon regions from the GTF as `parseGTF.pl` does, annotates
each cluster against them with `mergePeaks`, measures the distance to the
closest annotated TSS, and learns the input threshold: true positives are
regions around annotated TSSs (first exons, plus single exons with
`-includeSingleExons`), false positives are downstream exons (plus single
exons with `-includeSingleExons`) away from true positives and from
antisense clusters, and the threshold is the log2 ratio with the largest
difference between the two cumulative distributions (or the smallest
hypergeometric p-value with `-fisherExact`), written to
`<prefix>.inputDistribution.txt`. If either set is empty it falls back to
`-defaultLog2Fold`, as HOMER does.

Options that only matter with RNA-seq (`-minDistDiff`, `-maxRNALog2Fold`,
`-stableThreshold`, `-senseRegion`, `-rnaRegion`, `-noFilterRNA`,
`-rnaseqStrand`) are accepted and have the same (lack of) effect as in HOMER,
`-includeSingleExons`, `-fisherExact` and `-maxInputLog2Fold` only matter with
`-gtf`, and `-cpu` is accepted and ignored. `-rna`, `-metagene` with `-gtf`,
HOMER genome names and FASTA directories are rejected.

### csrnatss findpeaks

```sh
csrnatss findpeaks <tag directory> -size 100 -L 2 -ntagThreshold 3 > tsr.txt
```

The output is a HOMER peak file with the same header and columns as
`findPeaks -style tss` (peak ID, chromosome, start, end, strand, normalized tag
count, focus ratio, findPeaks score, fold change and p-value against the local
background, dispersion ratio and periodic ratio). The supported options have
HOMER's names and defaults for `-style tss`:

| Option | Meaning |
| --- | --- |
| `-style tss` | Accepted for compatibility; `tss` (or `tsr`) is the only style. |
| `-size <int>` | Peak size (default 150). |
| `-minDist <int>` | Minimum distance between peaks on the same strand (default twice the peak size). |
| `-ntagThreshold <num>` | Minimum tags per peak, expressed per 10 million tags in the library (see `-norm`). |
| `-tagThreshold <num>` | Minimum tags per peak, not normalized. |
| `-L <num>` | Fold enrichment over the local background required (default 2; 0 skips the local filter). |
| `-LP <num>` | Poisson p-value over the local background required (default 1e-4). |
| `-localSize <int>` | Size of the local background region (default 10000). |
| `-norm <num>` | Tag total used for normalization (default 1e7). |
| `-gsize <num>` | Genome size (default 2e9, or the tag directory's `gsizeEstimate` when that is smaller, as in HOMER). |
| `-o <file>` | Write to a file rather than stdout; `-o auto` writes `<tag directory>/tsr.txt` like findPeaks. |

Either `-ntagThreshold` or `-tagThreshold` is required, since HOMER's
FDR-based threshold (its default when neither is given) is not implemented;
`findcsRNATSS.pl` always passes `-ntagThreshold`.

## How exact is it?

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

## Performance

csrnatss processes one chromosome at a time and reads each chromosome's tags
once per step, where findPeaks reads them six times and allocates hash tables
with ten million buckets, and `findcsRNATSS.pl` runs a dozen Perl and C++
programs through temporary files. With `-size 100 -L 2 -ntagThreshold 3` on
the 16 Arabidopsis test libraries (0.6 to 2 million tag positions, macOS on
Apple silicon, best of three runs), `findpeaks` took 0.19 to 0.63 s against
0.82 to 2.68 s for findPeaks, and used 21 to 53 MB of memory against 146 to
245 MB. With the pipeline's full `findcsRNATSS.pl` command on the four
csRNA/input pairs and the TAIR10 FASTA, `call` took 0.7 to 1.5 s against 4.8
to 9.2 s, and used 34 to 65 MB against 149 to 187 MB for HOMER's largest
process. Much of csrnatss' memory goes to the chromosome sequence held while
cutting out the 2 kb windows, as in `homerTools extract`.

## Testing

`make test` runs two comparisons with HOMER. `tests/run_call.sh` runs
`findcsRNATSS.pl` and `csrnatss call` side by side (each in its own directory)
on real csRNA/input pairs with and without input, with a FASTA genome and
with `none`, on the synthetic test data (including input libraries called as
csRNA, which trigger HOMER's division by zero) and on edge cases, and compares
every output file under the rules above; with `CSRNATSS_TEST_HOMER_TWICE=1` it
also runs HOMER twice to separate HOMER's own run-to-run variation from real
differences. `tests/run.sh` runs HOMER's `findPeaks -style tss` and `csrnatss
findpeaks` side by side and compares the outputs, ignoring only the `# cmd =`
line. It needs HOMER's `bin/` directory on the `PATH`. Its parameter
grid covers peak sizes 100 and 150, `-L` 2 and 4, `-ntagThreshold` 3, 5 and
15, each with and without `-minDist 50`, plus a few runs exercising the other
options. The data sets, and how to point the script at other locations through
environment variables, are described at the top of `tests/run.sh`, `tests/run_call.sh` and
`tests/call_jobs.sh`; edge-case
tag directories (unsorted and paired-end files, fractional tag counts,
`chr`-style names, long reads, no genome size estimate) are generated by
`tests/make_edge_dirs.sh`, and gzipped copies of a few directories are
compared with HOMER's output on the uncompressed originals.

## Credits

All of the algorithms are Christopher Benner's, from HOMER (Heinz S, Benner C,
et al. Simple combinations of lineage-determining transcription factors prime
cis-regulatory elements required for macrophage and B cell identities. *Mol
Cell* 2010; 38(4):576-589), and csRNA-seq TSS calling is described in Duttke
SH, Chang MW, Heinz S, Benner C. Identification and dynamic quantification of
regulatory elements using total RNA. *Genome Res* 2019; 29(11):1836-1846. The
source files note which HOMER functions each part reproduces. Any errors in
the port are mine.
