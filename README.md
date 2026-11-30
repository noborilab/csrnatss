# csrnatss: HOMER's csRNA-seq TSS caller in C

csrnatss is a standalone C port of `findcsRNATSS.pl`, the transcription start
site (TSS) caller for capped small RNA sequencing (csRNA-seq) that ships with
[HOMER](http://homer.ucsd.edu/homer/) by Christopher Benner. The goal is
output identical to HOMER's, row for row and byte for byte, without needing a
HOMER installation, Perl, or HOMER's helper programs at run time.

The port is being written in stages. This version (0.1.0) covers the first
one, the `findpeaks` command, which reproduces the clustering step that
`findcsRNATSS.pl` delegates to HOMER's `findPeaks`:

```sh
findPeaks <tag directory> -style tss -L <fold> -size <size> -ntagThreshold <n> [-minDist <d>]
```

Input enrichment, GTF-based threshold selection and the `tss.txt`/`stats.txt`
outputs will follow in later stages, which will reuse the clustering module in
`src/tsspeaks.c`.

csrnatss is derived from HOMER's source code and, like HOMER, is free software
under the GNU General Public License version 3 or later (see `LICENSE` and
`AUTHORS`).

## Installation

Requires a C compiler (GCC or Clang), GNU Make and zlib (linked
dynamically). To build against a zlib outside the default search paths, such
as one in a conda environment, pass its locations to make:

```sh
make CPPFLAGS=-I$CONDA_PREFIX/include LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
```

```sh
cd csrnatss
make           # or `make release`
make test      # compare against HOMER (optional, see Testing below)
make install   # copy csrnatss to /usr/local/bin (optional, PREFIX=... to change)
```

`make debug` builds with the address and undefined behaviour sanitizers.
Please do not add `-ffast-math` or change `-ffp-contract` when building,
because exact agreement with HOMER depends on the compiler's default floating
point behaviour, which is also how HOMER itself is compiled.

## Usage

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

Every data row is identical to HOMER's, and so is every `#` header line except
`# cmd = ...`, which records the command line and therefore names a different
program. The tag directory line prints the path as given, as HOMER does.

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

- HOMER's FDR and Poisson threshold modes (`-fdr`, `-poisson`, or no
  threshold option), input directories (`-i`), clonal filtering (`-C`) and the
  other peak styles.
- Tag directories stored as a single `genome.tags.tsv` file
  (`singleTagFile=true`) or holding methylation data (`mC=true`); both are
  rejected with an error.
- The progress messages on stderr follow HOMER's loosely and are not meant to
  be identical.

## Performance

csrnatss processes one chromosome at a time and reads each chromosome's tags
once, where findPeaks reads them six times and allocates hash tables with ten
million buckets. With `-size 100 -L 2 -ntagThreshold 3` on the 16 Arabidopsis
test libraries (0.6 to 2 million tag positions, macOS on Apple silicon, best of
three runs), csrnatss took 0.19 to 0.63 s against 0.82 to 2.68 s for findPeaks,
and used 21 to 53 MB of memory against 146 to 245 MB.

## Testing

`make test` runs `tests/run.sh`, which runs HOMER's `findPeaks -style tss` and
`csrnatss findpeaks` side by side and compares the outputs, ignoring only the
`# cmd =` line. It needs HOMER's `bin/` directory on the `PATH`. The parameter
grid covers peak sizes 100 and 150, `-L` 2 and 4, `-ntagThreshold` 3, 5 and
15, each with and without `-minDist 50`, plus a few runs exercising the other
options. The data sets, and how to point the script at other locations through
environment variables, are described at the top of `tests/run.sh`; edge-case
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
