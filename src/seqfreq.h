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

// <prefix>.tss.txt.freq.tsv as `annotatePeaks.pl ... -size 2000 -hist 1 -di`
// writes it, via `homerTools extract` and `homerTools freq`.

#ifndef CSRNATSS_SEQFREQ_H
#define CSRNATSS_SEQFREQ_H

#include <stdio.h>

typedef struct seq_region_s {
  const char *chr;
  int start, end;   // 1-based inclusive, may extend past the chromosome
  char strand;      // 0 = +, 1 = -
  int id;           // caller's index, passed back by seqfreq_extract
} seq_region_t;

// Positions run from offset to offset + 2 * |offset|, one bin more than
// homerTools counts, so the last row is zeros. Returns 0 on success.
int seqfreq_histogram(FILE *out, const char *fasta, seq_region_t *regions,
    int n, int offset, int maxlen, const char *cmd);

// `homerTools extract`, calling fn for each sequence in homerTools' order
int seqfreq_extract(const char *fasta, seq_region_t *regions, int n,
    void (*fn)(void *data, const seq_region_t *r, const char *seq), void *data);

// The default (clean) extractor whatever the mode, storing each region's
// sequence as out[id] (strand ignored, so always the + strand), in parallel
// with -cpu. For report-only features that HOMER does not compute.
int seqfreq_extract_plain(const char *fasta, seq_region_t *regions, int n,
    char **out);

#endif
