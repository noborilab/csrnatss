# csrnatss: a standalone csRNA-seq TSS caller

A C port of `findcsRNATSS.pl`, the csRNA-seq transcription start site caller from
[HOMER](http://homer.ucsd.edu/homer/) by Christopher Benner. It gives the same TSS
calls as HOMER without needing HOMER, Perl or HOMER's helper programs, and runs about
5 to 20 times faster in a fraction of the memory.

* Call TSSs from csRNA and input tag directories: [csrnatss call](#csrnatss-call)
* Cluster tags into TSS regions: [csrnatss findpeaks](#csrnatss-findpeaks)

## Installation

Requires gcc/clang, GNU Make and zlib. Tested on macOS.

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

The genome is a FASTA file or `none`, and the annotation an uncompressed GTF. HOMER's
preconfigured genomes (such as `tair10`), RNA-seq (`-rna`) and `-metagene` with `-gtf`
are not supported. Run `csrnatss call -h` for all options.

## csrnatss findpeaks

The clustering step `findcsRNATSS.pl` delegates to HOMER's `findPeaks -style tss`, with
the same options and output.

```sh
csrnatss findpeaks tagdir -size 100 -L 2 -ntagThreshold 3 > tsr.txt
```

One of `-ntagThreshold` or `-tagThreshold` is required, since HOMER's FDR threshold is
not implemented. Run `csrnatss findpeaks -h` for all options.

## Differences from HOMER

The calls, scores, counts and statistics are identical to HOMER's, which `make test`
checks on real and synthetic data. The output differs only where HOMER is not
reproducible between its own runs:

* Rows of `tss.txt` and `alltss.txt` come in a fixed order, where HOMER uses Perl's
  hash order.
* With `-gtf`, when several annotated TSSs are equally close to a cluster, the
  "Closest TSS" name columns pick one deterministically, where HOMER picks one in hash
  order.
* The "Random number used" line in `stats.txt` is derived from the command line, so
  repeated runs give identical files.

csrnatss also reads gzipped tag files (`<chr>.tags.tsv.gz`), with the same results.

HOMER breaks ties between equally high candidate positions with the C library's
`qsort()`, whose tie order differs between platforms, so HOMER's calls differ slightly
between macOS and Linux (about 1% of clusters). csrnatss does the same so that it
matches HOMER on the same platform. It has only been verified on macOS so far.

See [NOTES.md](NOTES.md) for the details of how HOMER's behaviour is reproduced.

## Credits

The algorithms are Christopher Benner's, from HOMER (Heinz S, Benner C, et al. *Mol
Cell* 2010; 38(4):576-589). csRNA-seq TSS calling is described in Duttke SH, Chang MW,
Heinz S, Benner C. *Genome Res* 2019; 29(11):1836-1846. Like HOMER, csrnatss is
licensed under the GNU GPL version 3 or later.
