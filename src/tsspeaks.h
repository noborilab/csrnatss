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

// Port of HOMER's `findPeaks <tagdir> -style tss` (PeakFinder::findPeaks in
// findPeaks.cpp and the methods it calls in SeqTag.cpp). HOMER runs each
// stage over the whole genome, but only the global sums and the final order
// mix chromosomes, so here every stage runs on one chromosome at a time and
// tss_cluster_finish() does the rest.

#ifndef CSRNATSS_TSSPEAKS_H
#define CSRNATSS_TSSPEAKS_H

#include <stdio.h>
#include "tagdir.h"

typedef struct tss_params_s {
  int peak_size;          // -size (findcsRNATSS.pl default 150)
  int min_dist;           // -minDist; 0 means 2 x peak size
  int local_size;         // -localSize (default 10000)
  double local_fold;      // -L (default 2 for -style tss)
  double poisson_local;   // -LP (default 1e-4)
  double tag_thresh;      // -tagThreshold or -ntagThreshold value
  int normalize_thresh;   // 1 if -ntagThreshold was given
  double norm_total;      // -norm (default 1e7)
  long long gsize;        // -gsize (default 2e9)
  int have_thresh;        // a threshold option was given
} tss_params_t;

void tss_params_default(tss_params_t *p);

// Returns 0 if opt is not one of the findPeaks options above.
int tss_params_set(tss_params_t *p, const char *opt, const char *val);

typedef struct tss_peak_s {
  int chr;                // index into tagdir_t.chr (chrcmp order)
  int pid;                // HOMER's per-chromosome peak number
  unsigned int hash;      // homer_hash() of the peak name "<chr>-<pid>"
  int start, end;
  int ref_pos;
  int tag_start, tag_end;
  int fix_start, fix_end; // tag_start/tag_end when setDefaultPeakOrder ran
  char strand;
  float v;                // normalized tag count
  float focus_ratio;
  float score;            // "findPeaks Score" (putative peak height)
  float count;            // raw tag count in the final peak
  double local_fold, local_pvalue;
  double dispersion, periodic;
  double cnt;             // scratch: result of the last tag count
  // Filled temporarily by tss_add_tag_library().
  homer_tag_t *rtags;
  int nrtags, rcap;
} tss_peak_t;

typedef struct tss_result_s {
  tss_peak_t *peaks;           // in output order after tss_cluster_finish()
  int npeaks, cap;
  // Header quantities (PeakFinder members)
  double total_tags;          // tags->totalTags, from tagInfo.txt
  double tags_used;           // tagsUsedForClustering
  double tags_in_peaks;
  long long gsize;
  int min_dist;
  float tag_thresh;           // after -ntagThreshold normalization
  float tbp;                  // as printed (approxFdrTable)
  float tpp;
  float min_count;            // minimum putative peak height
  float norm_factor;
  double tbp_tags;            // TagLibrary::tbp (strand-halved)
  int num_putative;           // HOMER's numFilterPeaks
  int num_local_filtered;     // localPeaks
  int num_local_checked;
} tss_result_t;

// Genome size and threshold rules of findPeaks.cpp main() and
// PeakFinder::checkParameters.
void tss_cluster_init(tss_result_t *res, tss_params_t *par, const tagdir_t *td);

void tss_cluster_chr(tss_result_t *res, const tss_params_t *par,
    const tagdir_t *td, int chr, const chrtags_t *ct);

void tss_cluster_finish(tss_result_t *res, const tss_params_t *par,
    const tagdir_t *td);

// PeakFinder::print and PeakLibrary::print
void tss_print_header(FILE *fp, const tss_result_t *res,
    const tss_params_t *par, const char *tagdir, const char *cmd);
void tss_print_peaks(FILE *fp, const tss_result_t *res,
    const tss_params_t *par, const tagdir_t *td);

void tss_cluster_run(tss_result_t *res, tss_params_t *par, const tagdir_t *td);

void tss_result_free(tss_result_t *res);

// Also used for getPeakTags in callcs.c and annot.c, since getPeakTags runs
// the same ChrPeaks code (ChrPeaks::sort, countPeakTagsLowMemory for
// same-strand tags with each count left in ->cnt, and the normalized count
// column of Peak::print).
void tss_sort_chr(tss_peak_t **arr, int n);
void tss_count_tags(tss_peak_t **arr, int n, const chrtags_t *ct);

// Which tags count for -rnaseqStrand: those on the region's strand, the
// opposite one or both.
enum { TSS_STRAND_SAME, TSS_STRAND_OPPOSITE, TSS_STRAND_BOTH };
void tss_count_tags_strand(tss_peak_t **arr, int n, const chrtags_t *ct,
    int mode);
int tss_format_value(char *buf, size_t size, float v);

// getPeakTags -center (PeakLibrary::centerPeaks), i.e. setPeakTagSizeRefPos,
// addTagLibrary and Peak::centerPeak.
void tss_set_tag_size_ref_pos(tss_peak_t **arr, int n, int so, int eo);
void tss_add_tag_library(tss_peak_t **arr, int n, const chrtags_t *ct);
void tss_center_peak(tss_peak_t *pk, int frag);
void tss_free_peak_tags(tss_peak_t **arr, int n);

#endif
