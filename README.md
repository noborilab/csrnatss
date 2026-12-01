# csrnatss: a standalone csRNA-seq TSS caller

A C port of `findcsRNATSS.pl`, the csRNA-seq transcription start site caller from
[HOMER](http://homer.ucsd.edu/homer/) by Christopher Benner. It uses HOMER's method
without needing HOMER, Perl or HOMER's helper programs, and runs about 5 to 20 times
faster in a fraction of the memory. By default it fixes a few HOMER bugs; with
`-homerCompat` its output is identical to HOMER's.

* Call TSSs from csRNA and input tag directories: [csrnatss call](#csrnatss-call)
* Cluster tags into TSS regions: [csrnatss findpeaks](#csrnatss-findpeaks)
* Measure TSS shape: [csrnatss shape](#csrnatss-shape)

## Installation

Requires gcc/clang, GNU Make, zlib and POSIX threads. Tested on macOS.

```sh
git clone https://github.com/noborilab/csrnatss
cd csrnatss
make release
make test     # optional, needs HOMER on the PATH to compare against
```

`make test` runs on the small synthetic and edge-case data in `tests/data`. To add real
libraries, copy `tests/local.env.example` to `tests/local.env` and fill in the paths.

To link a zlib outside the default search paths, such as a conda environment's:

```sh
make release CPPFLAGS=-I$CONDA_PREFIX/include LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
```

Don't build with `-ffast-math` or a changed `-ffp-contract`, since matching HOMER's
numbers depends on the default floating point behaviour.

## csrnatss call

Takes the same arguments as `findcsRNATSS.pl` and writes the same files
(`<prefix>.tss.txt`, `.alltss.txt`, `.stats.txt`, and with `-gtf` and `-i`
`.inputDistribution.txt`, and with a FASTA genome `.tss.txt.freq.tsv`).

```sh
csrnatss call csRNA_tagdir -i input_tagdir -o out -genome genome.fa -gtf genes.gtf \
    -size 100 -ntagThreshold 3 -pseudoCount 1 -defaultLog2Fold 1 -L 2 -includeSingleExons
```

The genome is a FASTA file or `none`, and the annotation a GTF, plain or gzipped. RNA-seq
(`-rna`, a tag directory of read 5' ends on the RNA strand) adds the RNA-seq filter and
the stable/unstable calls. HOMER's preconfigured genomes (such as `tair10`) and
`-metagene` with `-gtf` are not supported. Run `csrnatss call -h` for all options.

Without `-homerCompat`, clusters may be 50 bp apart by default and pass two read
filters (a median read length above 24 nt, and no pile of reads on one base
without an initiator). `-sensitive` adds TSS clusters found without the local
background filter (`-L 0`), labelled `sensitive` rather than `core` and required
to have a YR initiator. Each tier's filters can be changed, and `-tierOverlap`
chooses which of overlapping core and sensitive clusters to keep. See
[NOTES.md](NOTES.md#sensitive-tier-and-read-filters) for the options and how they
were chosen.

## csrnatss findpeaks

The clustering step `findcsRNATSS.pl` delegates to HOMER's `findPeaks -style tss`, with
the same options and output.

```sh
csrnatss findpeaks tagdir -size 100 -L 2 -ntagThreshold 3 > tsr.txt
```

One of `-ntagThreshold` or `-tagThreshold` is required, since HOMER's FDR threshold is
not implemented. Run `csrnatss findpeaks -h` for all options.

## csrnatss shape

TSS shape of given regions in one or more tag directories, as the tssUtils R package
computes it from bigWigs (peak position, entropy, diversity, score percentiles), plus
read features such as the initiator context and read-length mix, and optionally the
thick BED files of the csRNA-seq pipeline's annotation:

```sh
csrnatss shape results/tagdir/lib1 results/tagdir/lib2 -regions results/tss.final.bed \
    -normFactors results/norm_factors.txt -thick q1_q9,q2_q8,q5,max,median -o tss
```

`call` writes the same metrics for its own clusters to `<prefix>.shape.txt`. See
[NOTES.md](NOTES.md#shape-metrics-and-read-features) for the definitions.

## Differences from HOMER

By default csrnatss keeps HOMER's method but fixes some of its bugs and its
dependence on the C library's sort order, which changes the calls for under 1%
of TSS clusters; [NOTES.md](NOTES.md#default-mode) lists the fixes and their effect.
With `-homerCompat`, both commands reproduce HOMER instead, bugs included, and
`make test` checks that the calls, scores, counts and statistics are identical to
HOMER's (on the same platform, since HOMER's ties depend on its C library). Either
way, rows of `tss.txt` and `alltss.txt` come in a fixed order rather than Perl's hash
order, the "Closest TSS" name columns pick one of several equally close TSSs
deterministically, and the "Random number used" line in `stats.txt` is derived from
the command line, so repeated runs give identical files.

csrnatss also reads gzipped tag files (`<chr>.tags.tsv.gz`), with the same results.

With `-z` (or `-gzip`), every command gzips each file it writes (`out.tss.txt.gz` and
so on, or the `findpeaks` output on stdout), with the same content and identical
compressed bytes from run to run.

With `-cpu <n>` (in every command), csrnatss works on up to n chromosomes at a time
using threads. The output does not depend on n, and memory grows with the number of
chromosomes held at once (see [NOTES.md](NOTES.md#other-behaviour)).

## Credits

The algorithms are Christopher Benner's, from HOMER (Heinz S, Benner C, et al. *Mol
Cell* 2010; 38(4):576-589). csRNA-seq TSS calling is described in Duttke SH, Chang MW,
Heinz S, Benner C. *Genome Res* 2019; 29(11):1836-1846. Like HOMER, csrnatss is
licensed under the GNU GPL version 3 or later.

## AI disclosure

AI coding assistants were used in the making of this tool, including its code, tests and
documentation.
