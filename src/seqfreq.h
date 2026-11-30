/*
 *   csrnatss: a standalone port of HOMER's csRNA-seq TSS caller.
 *   Copyright (C) 2026  Benjamin Jean-Marie Tremblay
 *
 *   Ported from HOMER, Copyright (C) 2009-2014  Christopher Benner
 *   <cbenner@salk.edu>, also distributed under the GNU GPL version 3 or
 *   later. See AUTHORS and README.md for details.
 *
 *   This program is free software: you can redistribute it and/or modify
 *   it under the terms of the GNU General Public License as published by
 *   the Free Software Foundation, either version 3 of the License, or
 *   (at your option) any later version.
 *
 *   This program is distributed in the hope that it will be useful,
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *   GNU General Public License for more details.
 *
 *   You should have received a copy of the GNU General Public License
 *   along with this program.  If not, see <https://www.gnu.org/licenses/>.
 *
 */

// Nucleotide and dinucleotide frequencies around TSS clusters, reproducing
// what findcsRNATSS.pl writes to <prefix>.tss.txt.freq.tsv with
// `annotatePeaks.pl <prefix>.tss.txt <fasta> -size 2000 -hist 1 -di`:
// sequences are cut from a single FASTA file as `homerTools extract` does
// (PeakLibrary::extractSequence and ChrPeaks::extractSequence in SeqTag.cpp),
// counted per position as `homerTools freq` does (NucleotideFreq), and
// printed as annotatePeaks.pl's histogram.

#ifndef CSRNATSS_SEQFREQ_H
#define CSRNATSS_SEQFREQ_H

#include <stdio.h>

typedef struct seq_region_s {
  const char *chr;
  int start, end;   // 1-based inclusive, may extend past the chromosome
  char strand;      // 0 = +, 1 = -
  int id;           // caller's index, passed back by seqfreq_extract
} seq_region_t;

// Extracts every region from the FASTA file and writes the histogram with
// positions offset .. offset + 2 * |offset| (annotatePeaks prints one more
// bin than homerTools counts, which comes out as a row of zeros), using the
// first maxlen bases of each sequence. cmd is the annotatePeaks.pl command
// shown in the header. Returns 0 on success.
int seqfreq_histogram(FILE *out, const char *fasta, seq_region_t *regions,
    int n, int offset, int maxlen, const char *cmd);

// `homerTools extract <regions> <fasta>`: calls fn for every sequence in
// the order homerTools writes them (FASTA order, then position).
int seqfreq_extract(const char *fasta, seq_region_t *regions, int n,
    void (*fn)(void *data, const seq_region_t *r, const char *seq), void *data);

#endif
