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

// TSS shape metrics as the tssUtils R package computes them from stranded
// bigWigs (tssShape(), calcPctiles(), shannonEntropy(), simpsonDiversity()
// and aggregateTSSShape()), here from a tag directory's 5' ends, plus
// report-only read features of each region (initiator context,
// concentration, read lengths, duplication). Used by `call` for its
// <prefix>.shape.txt and by the `shape` command.

#ifndef CSRNATSS_SHAPE_H
#define CSRNATSS_SHAPE_H

#include <stdio.h>
#include "tagdir.h"

typedef struct shape_opts_s {
  double min_score;       // shannon/simpson drop scores below this
  const double *pct;      // reported percentiles
  int npct;
  int bigwig;             // scores as the pipeline's bigWig holds them
  double scale;           // with bigwig: the library's mult.per.million
  const char *srna;       // 0/1 flags for read lengths 0..SHAPE_MAXLEN
} shape_opts_t;

#define SHAPE_MAXLEN 4096

typedef struct shape_region_s {
  int start, end;         // 1-based, inclusive
  char strand;            // 0 = +, 1 = -
  const char *seq;        // + strand bases start-1 .. end+1, or NULL
} shape_region_t;

typedef struct shape_row_s {
  // Shape (tssShape): has == 0 means no signal in the region (all NA)
  int has;
  int max_pos;
  double max_score, shannon, simpson;   // NAN for NA
  int dec[11];            // positions at 1e-99, 0.1, ..., 0.9, 1
  // Read features: reads == 0 means NA
  double reads, top_frac;
  int npos;
  char init_m1, init_p1;  // 0 without a sequence
  double yr_frac, rp1_frac;             // NAN without a sequence
  double med_len, len1_frac, len2_frac, srna_frac;  // NAN without lengths
  double frag_per_read, single_frac;
} shape_row_t;

// Fills rows[k] for regions[k], k < n, all on the chromosome whose tags are
// in ct (NULL if the library has none). pcts receives npct positions per
// row (0 for NA). Regions may overlap and come in any order.
void shape_regions(const shape_opts_t *o, const shape_region_t *regions,
    int n, const chrtags_t *ct, shape_row_t *rows, int *pcts);

// Percentile of the reported list as a column name ("pct0.1").
void shape_pct_name(char *buf, size_t n, double pct);

// Value of a percentile spec such as "0.1" or "1e-99" (quits if invalid).
void shape_parse_pcts(const char *spec, double **pct, int *npct);
char *shape_parse_sizes(const char *spec);

// The column header block of shape.txt (definitions as comment lines).
void shape_print_header(FILE *fp, const shape_opts_t *o, const char *lead,
    int extra);
void shape_print_row(FILE *fp, const shape_opts_t *o, const shape_row_t *r,
    const int *pcts);

int cmd_shape(int argc, char **argv, const char *cmd);

#endif
