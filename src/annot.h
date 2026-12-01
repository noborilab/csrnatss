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

// The -gtf path of findcsRNATSS.pl, covering parseGTF.pl, the mergePeaks
// -cobound runs, getPeakTags -center and annotatePeaks.pl on the true and
// false positive regions, the input and RNA-seq thresholds learned from
// them (inputDistribution.txt, rnaDistribution.txt) and the annotation
// columns of the TSS tables.

#ifndef CSRNATSS_ANNOT_H
#define CSRNATSS_ANNOT_H

#include "tagdir.h"
#include "tsspeaks.h"

typedef struct annot_opts_s {
  const char *gtf;
  const char *fasta;          // NULL for -genome none
  const tagdir_t *cs, *in;    // in is NULL without -i
  const tagdir_t *rna;        // NULL without -rna
  const char *cs_total, *in_total, *rna_total;  // tagInfo.txt totals as Perl reads them
  const char *rnaregion;      // -rnaRegion
  int rna_mode;               // -rnaseqStrand (TSS_STRAND_*)
  double min_dist_diff;       // -minDistDiff, for a warning only
  int include_single;         // -includeSingleExons
  int fisher;                 // -fisherExact
  double pc;                  // -pseudoCount
  const char *prefix;         // for <prefix>.inputDistribution.txt
  int gz;                     // -z: gzip it
  // With a sensitive tier, the clusters before this index (the core ones) are the
  // only ones whose antisense windows take exons out of the false-positive set, so
  // that the thresholds are those of a run without the tier; 0 means all.
  int nthresh;
} annot_opts_t;

// Annotation columns, one row per cluster
typedef struct annot_row_s {
  const char *ann;            // "annotation"
  char *anngene;              // "gene associated with annotation"
  int has_dist;               // a closest TSS exists ("NA" otherwise)
  long dist;                  // "Closest TSS distance"
  char *trans, *gene, *symbol, *type;  // other "Closest TSS" columns
  char *dist2donor, *donor;   // splice donor columns
} annot_row_t;

typedef struct annot_result_s {
  annot_row_t *rows;
  int have_thresh;            // threshold learned (TP and FP both present)
  double thresh;              // log2 fold vs. input
  double maxdiff;             // Maximum CDF difference (min p with -fisherExact)
  int ntp, nfp;               // Total TP / FP regions
  int have_rthresh;           // the same against RNA-seq
  double rthresh, rmaxdiff;
  int ntp_rna, nfp_rna;
} annot_result_t;

// May exit like Perl does when a log2 ratio divides by zero.
void annot_run(const annot_opts_t *o, const tss_result_t *res,
    const tagdir_t *td, annot_result_t *out);
void annot_free(annot_result_t *out, int n);

#endif
