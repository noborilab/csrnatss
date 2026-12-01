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

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "compat.h"
#include "homerutil.h"
#include "pool.h"
#include "tsspeaks.h"
#include "util.h"

// SeqTag.h
#define DEFAULT_GSIZE               2000000000LL
#define DEFAULT_NORM_TOTAL          1e7
#define FINDPEAKS_MINDIST_DEFAULT   2.0
#define DEFAULT_TSS_DISPERSION_SIZE 5
#define PEAKRATIO_TOLERANCE_BP      5
#define STRAND_POSITIVE             0

// findPeaks.cpp sets the fragment length to 1 for -style tss
#define TSS_FRAGMENT_LENGTH 1

void tss_params_default(tss_params_t *p) {
  p->peak_size = 150;
  p->min_dist = 0;
  p->local_size = 10000;
  p->local_fold = 2.0;
  p->poisson_local = 0.0001;
  p->tag_thresh = 0.0;
  p->normalize_thresh = 0;
  p->norm_total = DEFAULT_NORM_TOTAL;
  p->gsize = DEFAULT_GSIZE;
  p->have_thresh = 0;
}

// Parsed with sscanf() as in findPeaks.cpp main(), so a malformed number
// keeps the previous value, or for -L, -LP, -localSize and -minDist the odd
// fallback HOMER initializes its temporary with.
int tss_params_set(tss_params_t *p, const char *opt, const char *val) {
  if (strcmp(opt, "-size") == 0) {
    (void)sscanf(val, "%d", &p->peak_size);
  } else if (strcmp(opt, "-minDist") == 0) {
    int md = 0;
    (void)sscanf(val, "%d", &md);
    if (md < 1) {
      fprintf(stderr, "!!! -minDist set to a value less than 1 - must be 1 or greater.  Using default...\n");
      md = 0;
    }
    p->min_dist = md;
  } else if (strcmp(opt, "-ntagThreshold") == 0) {
    double f = 0.0;
    (void)sscanf(val, "%lf", &f);
    p->tag_thresh = f;
    p->normalize_thresh = 1;
    p->have_thresh = 1;
  } else if (strcmp(opt, "-tagThreshold") == 0 || strcmp(opt, "-minReadDepth") == 0) {
    double f = 0.0;
    (void)sscanf(val, "%lf", &f);
    p->tag_thresh = f;
    p->have_thresh = 1;
  } else if (strcmp(opt, "-L") == 0) {
    double f = 4.0;
    (void)sscanf(val, "%lf", &f);
    p->local_fold = f;
  } else if (strcmp(opt, "-LP") == 0) {
    double f = 1.0;
    (void)sscanf(val, "%lf", &f);
    p->poisson_local = f;
  } else if (strcmp(opt, "-localSize") == 0) {
    int s = 0;
    (void)sscanf(val, "%d", &s);
    p->local_size = s;
  } else if (strcmp(opt, "-norm") == 0) {
    (void)sscanf(val, "%lf", &p->norm_total);
  } else if (strcmp(opt, "-gsize") == 0) {
    double dsize = 0.0;
    (void)sscanf(val, "%lf", &dsize);
    p->gsize = (long long)dsize;
  } else {
    return 0;
  }
  return 1;
}

// Comparators -----------------------------------------------------------------

// cmpPeaks (SeqTag.cpp), used by ChrPeaks::sort
static int cmp_peaks(const void *a, const void *b) {
  const tss_peak_t *pa = *(tss_peak_t *const *)a;
  const tss_peak_t *pb = *(tss_peak_t *const *)b;
  if (pa->chr < pb->chr) return -1;
  if (pa->chr > pb->chr) return 1;
  if (pa->tag_start < pb->tag_start) return -1;
  if (pa->tag_start > pb->tag_start) return 1;
  if (pa->tag_end < pb->tag_end) return -1;
  if (pa->tag_end > pb->tag_end) return 1;
  if (pa->strand < pb->strand) return -1;
  if (pa->strand > pb->strand) return 1;
  if (fixed(FIX_TIES) && pa->pid != pb->pid) return pa->pid < pb->pid ? -1 : 1;
  return 0;
}

// cmpPeaks as setDefaultPeakOrder() sees it, on the tag window saved after
// setPeakTagSizeFixed(0,0)
static int cmp_peaks_fixed(const void *a, const void *b) {
  const tss_peak_t *pa = *(tss_peak_t *const *)a;
  const tss_peak_t *pb = *(tss_peak_t *const *)b;
  if (pa->chr < pb->chr) return -1;
  if (pa->chr > pb->chr) return 1;
  if (pa->fix_start < pb->fix_start) return -1;
  if (pa->fix_start > pb->fix_start) return 1;
  if (pa->fix_end < pb->fix_end) return -1;
  if (pa->fix_end > pb->fix_end) return 1;
  if (pa->strand < pb->strand) return -1;
  if (pa->strand > pb->strand) return 1;
  if (fixed(FIX_TIES) && pa->pid != pb->pid) return pa->pid < pb->pid ? -1 : 1;
  return 0;
}

// sortPeakNames (SeqTag.cpp), used by PeakLibrary::print
static int cmp_peak_output(const void *a, const void *b) {
  const tss_peak_t *pa = *(tss_peak_t *const *)a;
  const tss_peak_t *pb = *(tss_peak_t *const *)b;
  float v1 = pa->v;
  float v2 = pb->v;
  if (v1 < v2) return 1;
  if (v2 < v1) return -1;
  if (pa->chr < pb->chr) return -1;
  if (pa->chr > pb->chr) return 1;
  if (pa->start > pb->start) return 1;
  if (pa->start < pb->start) return -1;
  if (fixed(FIX_TIES)) {
    if (pa->strand != pb->strand) return pa->strand < pb->strand ? -1 : 1;
    if (pa->end != pb->end) return pa->end < pb->end ? -1 : 1;
    if (pa->pid != pb->pid) return pa->pid < pb->pid ? -1 : 1;
  }
  return 0;
}

typedef struct {
  unsigned int k1, k2;
  int chr, pid;
  tss_peak_t *p;
} key_order_t;

static int cmp_key_order(const void *a, const void *b) {
  const key_order_t *x = a, *y = b;
  if (x->k1 != y->k1) return x->k1 < y->k1 ? -1 : 1;
  if (x->k2 != y->k2) return x->k2 < y->k2 ? -1 : 1;
  if (x->chr != y->chr) return x->chr < y->chr ? -1 : 1;
  if (x->pid != y->pid) return x->pid < y->pid ? -1 : 1;
  return 0;
}

// Hashtable::keys() order of a PeakLibrary, i.e. insertion order stably
// sorted by hash % table size. The putative library (10^7 buckets) is filled
// by (chr, pid) and each later one (10^6) from the previous one's keys, so
// nlevels == 1 gives (hash % 10^7, chr, pid) and 2 adds hash % 10^6 in
// front. The keys are unique, so qsort() is safe.
static void order_by_keys(tss_peak_t **arr, int n, int nlevels) {
  if (n < 2) return;
  key_order_t *k = xmalloc(sizeof(key_order_t) * n);
  for (int i = 0; i < n; i++) {
    unsigned int h = arr[i]->hash;
    if (nlevels == 1) {
      k[i].k1 = h % HOMER_PUTATIVE_HASH_SIZE;
      k[i].k2 = 0;
    } else {
      k[i].k1 = h % HOMER_DEFAULT_HASH_SIZE;
      k[i].k2 = h % HOMER_PUTATIVE_HASH_SIZE;
    }
    k[i].chr = arr[i]->chr;
    k[i].pid = arr[i]->pid;
    k[i].p = arr[i];
  }
  qsort(k, n, sizeof(key_order_t), cmp_key_order);
  for (int i = 0; i < n; i++) arr[i] = k[i].p;
  free(k);
}

// Library operations ----------------------------------------------------------

// ChrPeaks::sort, which skips arrays below two peaks
void tss_sort_chr(tss_peak_t **arr, int n) {
  if (n < 2) return;
  qsort(arr, n, sizeof(tss_peak_t *), cmp_peaks);
}

// PeakLibrary::addPeak(Peak*) copies through the Peak constructor, which
// resets the tag window but keeps refPos.
static void copy_into_library(tss_peak_t **arr, int n) {
  for (int i = 0; i < n; i++) {
    arr[i]->tag_start = arr[i]->start;
    arr[i]->tag_end = arr[i]->end;
  }
}

// PeakLibrary::setPeakTagSizeRefPos(NULL_OFFSET, so, eo), with its sortChr()
void tss_set_tag_size_ref_pos(tss_peak_t **arr, int n, int so, int eo) {
  for (int i = 0; i < n; i++) {
    tss_peak_t *p = arr[i];
    p->ref_pos = (p->start + p->end) / 2;
    if (p->strand == 0) {
      p->tag_start = p->ref_pos + so;
      p->tag_end = p->ref_pos + eo;
    } else {
      p->tag_start = p->ref_pos - eo;
      p->tag_end = p->ref_pos - so;
    }
  }
  tss_sort_chr(arr, n);
}

// PeakLibrary::setPeakTagSizeFixed(0, 0), with its sortChr()
static void set_tag_size_fixed(tss_peak_t **arr, int n) {
  for (int i = 0; i < n; i++) {
    tss_peak_t *p = arr[i];
    p->tag_start = p->start;
    p->tag_end = p->end;
    p->ref_pos = p->strand == 0 ? p->start : p->end;
  }
  tss_sort_chr(arr, n);
}

// Running maximum of tag_end.
static int *finished_lengths(tss_peak_t **arr, int n) {
  int *f = xmalloc(sizeof(int) * n);
  for (int i = 0; i < n; i++) {
    if (i == 0) {
      f[i] = arr[i]->tag_end;
    } else {
      f[i] = f[i - 1] > arr[i]->tag_end ? f[i - 1] : arr[i]->tag_end;
    }
  }
  return f;
}

// ChrPeaks::countPeakTagsLowMemory, STRAND_SEPARATE and COUNT_MODE_TOTAL.
// When two same-strand peaks share a tagStart only the first in array order
// gets the tag, which is why the array order must match HOMER's.
void tss_count_tags(tss_peak_t **arr, int n, const chrtags_t *ct) {
  if (n == 0) return;
  int *fin = finished_lengths(arr, n);
  for (int i = 0; i < n; i++) arr[i]->cnt = 0.0;
  int pi = 0;
  for (int i = 0; i < ct->n; i++) {
    int p = ct->tags[i].p;
    int d = ct->tags[i].d;
    float v = ct->tags[i].v;
    if (p < arr[pi]->tag_start) continue;
    int stop = 0;
    while (p > fin[pi]) {
      pi++;
      if (pi >= n) {
        stop = 1;
        break;
      }
    }
    if (stop) break;
    for (int j = pi; j < n; j++) {
      if (arr[j]->strand != d) continue;
      if (p >= arr[j]->tag_start && p <= arr[j]->tag_end) arr[j]->cnt += v;
      // HOMER stops after the first window starting at p, so a second
      // window starting there misses the read.
      if (fixed(FIX_EDGES) ? p < arr[j]->tag_start : p <= arr[j]->tag_start) break;
    }
  }
  free(fin);
}

// Only default mode offers the other strands, so the order of regions
// sharing a tagStart (cmpPeaks sorts by strand last) does not matter here.
void tss_count_tags_strand(tss_peak_t **arr, int n, const chrtags_t *ct,
    int mode) {
  if (mode == TSS_STRAND_SAME) {
    tss_count_tags(arr, n, ct);
    return;
  }
  double *same = NULL;
  if (mode == TSS_STRAND_BOTH) {
    tss_count_tags(arr, n, ct);
    same = xmalloc(sizeof(double) * (n ? n : 1));
    for (int i = 0; i < n; i++) same[i] = arr[i]->cnt;
  }
  for (int i = 0; i < n; i++) arr[i]->strand ^= 1;
  tss_count_tags(arr, n, ct);
  for (int i = 0; i < n; i++) arr[i]->strand ^= 1;
  if (same != NULL) {
    for (int i = 0; i < n; i++) arr[i]->cnt += same[i];
    free(same);
  }
}

// Peak::addTag
static void peak_add_tag(tss_peak_t *pk, const homer_tag_t *t) {
  if (pk->nrtags == pk->rcap) {
    pk->rcap = pk->rcap ? pk->rcap * 2 : 16;
    pk->rtags = xrealloc(pk->rtags, sizeof(homer_tag_t) * pk->rcap);
  }
  homer_tag_t nt = *t;
  if (pk->strand == 0) {
    nt.p = nt.p - pk->ref_pos;
  } else {
    nt.p = pk->ref_pos - nt.p;
    nt.d = nt.d == 0 ? 1 : 0;
  }
  pk->rtags[pk->nrtags++] = nt;
}

// PeakLibrary::addTagLibrary, then Peak::sortTags
void tss_add_tag_library(tss_peak_t **arr, int n, const chrtags_t *ct) {
  if (n == 0) return;
  for (int i = 0; i < n; i++) arr[i]->nrtags = 0;
  int *fin = finished_lengths(arr, n);
  int pi = 0;
  for (int i = 0; i < ct->n; i++) {
    int p = ct->tags[i].p;
    if (p < arr[pi]->tag_start) continue;
    int stop = 0;
    while (p > fin[pi]) {
      pi++;
      if (pi >= n) {
        stop = 1;
        break;
      }
    }
    if (stop) break;
    for (int j = pi; j < n; j++) {
      if (p >= arr[j]->tag_start && p <= arr[j]->tag_end) {
        peak_add_tag(arr[j], &ct->tags[i]);
      }
      // HOMER stops after the first window starting at p, so a second
      // window starting there misses the read.
      if (fixed(FIX_EDGES) ? p < arr[j]->tag_start : p <= arr[j]->tag_start) break;
    }
  }
  free(fin);
  for (int i = 0; i < n; i++) {
    qsort(arr[i]->rtags, arr[i]->nrtags, sizeof(homer_tag_t), homer_cmp_tags);
  }
}

void tss_free_peak_tags(tss_peak_t **arr, int n) {
  for (int i = 0; i < n; i++) {
    free(arr[i]->rtags);
    arr[i]->rtags = NULL;
    arr[i]->nrtags = arr[i]->rcap = 0;
  }
}

// Peak::getCoverageTags with STRAND_SEPARATE
static homer_tag_t *coverage_tags(const tss_peak_t *pk, int frag, int *ncov) {
  int c = 0;
  homer_tag_t *cov = xmalloc(sizeof(homer_tag_t) * (pk->nrtags * 2 + 1));
  for (int i = 0; i < pk->nrtags; i++) {
    const homer_tag_t *t = &pk->rtags[i];
    if (t->d == 1) continue;
    memset(&cov[c], 0, sizeof(homer_tag_t) * 2);
    cov[c].v = t->v;
    cov[c].p = t->p;
    cov[c].d = 0;
    cov[c].len = t->len;
    c++;
    cov[c].d = 0;
    cov[c].len = t->len;
    if (t->d == 0) {
      cov[c].p = t->p + frag;
      cov[c].v = -1 * t->v;
    } else {
      cov[c].p = t->p - frag;
      cov[c - 1].v = -1 * t->v;
      cov[c].v = t->v;
    }
    c++;
  }
  *ncov = c;
  if (c < 1) {
    free(cov);
    return NULL;
  }
  qsort(cov, c, sizeof(homer_tag_t), homer_cmp_tags);
  int last = 0;
  for (int i = 1; i < c; i++) {
    if (cov[i].p == cov[last].p) {
      cov[last].v += cov[i].v;
    } else {
      last++;
      if (last == i) continue;
      cov[last] = cov[i];
    }
  }
  *ncov = last + 1;
  float total = 0.0;
  for (int i = 0; i < *ncov; i++) {
    total += cov[i].v;
    cov[i].v = total;
  }
  return cov;
}

// Peak::centerPeak. HOMER does this arithmetic in single precision.
void tss_center_peak(tss_peak_t *pk, int frag) {
  int ncov = 0;
  homer_tag_t *cov = coverage_tags(pk, frag, &ncov);
  if (ncov < 1) {
    pk->focus_ratio = 0.0;
    return;
  }
  float center_sum = 0;
  float center_n = 0;
  float max = 0;
  for (int i = 0; i < ncov; i++) {
    if (cov[i].v > max) {
      int diff = 1;
      int p = cov[i].p;
      if (i < ncov - 1) {
        diff = cov[i + 1].p - cov[i].p;
        p += diff / 2;
      }
      if (max < cov[i].v) {
        max = cov[i].v;
        center_sum = diff * p;
        center_n = diff;
      } else {
        center_sum += diff * p;
        center_n += diff;
      }
    }
  }
  free(cov);

  int offset = 0;
  if (center_n != 0) {
    int center_p = (int)(((double)center_sum) / ((double)center_n));
    offset = center_p;
    if (pk->strand == STRAND_POSITIVE) {
      pk->ref_pos += offset;
    } else {
      pk->ref_pos -= offset;
    }
    int half = (int)((pk->end - pk->start) / 2.0);
    pk->start = pk->ref_pos - half;
    pk->end = pk->ref_pos + half;
  }

  double total = 1.0;
  double good = 0.0;
  for (int i = 0; i < pk->nrtags; i++) {
    const homer_tag_t *t = &pk->rtags[i];
    if (t->d == 0) {
      if (t->p - PEAKRATIO_TOLERANCE_BP < offset) good += t->v;
    } else {
      if (t->p + PEAKRATIO_TOLERANCE_BP > offset) good += t->v;
    }
    total += t->v;
  }
  pk->focus_ratio = total > 0 ? good / total : 0.0;
}

// Peak::calculateTSSdispersion and calculateTSSperiodic, STRAND_SEPARATE
static void analyze_tss_pattern(tss_peak_t *pk) {
  const int r = DEFAULT_TSS_DISPERSION_SIZE;
  double total = 0, focus = 0;
  for (int i = 0; i < pk->nrtags; i++) {
    const homer_tag_t *t = &pk->rtags[i];
    if (t->d == 1) continue;
    if (t->p <= r && t->p >= -1 * r) focus += t->v;
    total += t->v;
  }
  pk->dispersion = total > 0.0 ? focus / total : 0.0;
  total = 0;
  double period = 0;
  for (int i = 0; i < pk->nrtags; i++) {
    const homer_tag_t *t = &pk->rtags[i];
    if (t->d == 1) continue;
    if (t->p <= r && t->p >= -1 * r) continue;
    int mod = abs(t->p) % 10;
    if (mod <= 2 || mod >= 8) period += t->v;
    total += t->v;
  }
  pk->periodic = total > 0.0 ? period / total : 0.0;
}

// Putative peaks --------------------------------------------------------------

// Same layout as HOMER's doubleIndex (SeqTag.h). The comparator looks at v
// alone, and the qsort() tie order decides which of two equally high
// candidates becomes a peak (see NOTES.md).
typedef struct {
  double v;
  double vp;
  unsigned int index;
  int position;
} double_index_t;

static int cmp_double_index(const void *a, const void *b) {
  const double_index_t *x = a, *y = b;
  double av = x->v;
  double bv = y->v;
  if (av < bv) return 1;
  if (av > bv) return -1;
  // Equal heights: the leftmost centre first, then the first tag record
  // (tags are sorted by position, strand and length).
  if (fixed(FIX_TIES)) {
    if (x->position != y->position) return x->position < y->position ? -1 : 1;
    if (x->index != y->index) return x->index < y->index ? -1 : 1;
  }
  return 0;
}

// ChrTags::findPutativePeaks with STRAND_SEPARATE and a positive minDist
static tss_peak_t *find_putative_peaks(const chrtags_t *ct, int chr,
    const char *chrname, int peak_size, int min_dist, double min_count,
    int *npeaks) {
  const homer_tag_t *tags = ct->tags;
  int n = ct->n;
  double_index_t *tc = xmalloc(sizeof(double_index_t) * (n ? n : 1));
  int *centers = xmalloc(sizeof(int) * (n ? n : 1));
  char *mask = xmalloc(n ? n : 1);
  memset(tc, 0, sizeof(double_index_t) * (n ? n : 1));

  int last_pos_index = -1, last_neg_index = -1;
  int last_pos_finish = -1, last_neg_finish = -1;
  int max_end = n > 0 ? tags[n - 1].p : 0;

  fprintf(stderr, "\t\tFinding peaks on %s (minCount=%.1lf), total tags positions = %d\n",
      chrname, min_count, n);

  for (int i = 0; i < n; i++) {
    float v = tags[i].v;
    char d = tags[i].d;
    tc[i].index = i;
    int p = tags[i].p;
    int start = i + 1;
    if (d == 0) {
      if (last_pos_finish >= i) {
        if (tags[last_pos_finish].p == p) {
          tc[i].v = tc[last_pos_index].v;
          tc[i].vp = tc[last_pos_index].vp;
          last_pos_index = i;
          continue;
        } else {
          tc[i].v = tc[last_pos_index].v - tags[last_pos_index].v;
          tc[i].vp = tc[last_pos_index].vp
            - tags[last_pos_index].v * (double)(tags[last_pos_index].p - p);
          start = last_pos_finish + 1;
        }
      } else {
        tc[i].v = v;
        tc[i].vp = 0;
      }
      last_pos_index = i;
    } else {
      if (last_neg_finish >= i) {
        if (tags[last_neg_finish].p == p) {
          tc[i].v = tc[last_neg_index].v;
          tc[i].vp = tc[last_neg_index].vp;
          last_neg_index = i;
          continue;
        } else {
          tc[i].v = tc[last_neg_index].v - tags[last_neg_index].v;
          tc[i].vp = tc[last_neg_index].vp
            - tags[last_neg_index].v * (double)(tags[last_neg_index].p - p);
          start = last_neg_finish + 1;
        }
      } else {
        tc[i].v = v;
        tc[i].vp = 0;
      }
      last_neg_index = i;
    }
    for (int j = start; j < n; j++) {
      int diff = tags[j].p - p;
      if (diff > peak_size) break;
      if (d != tags[j].d) continue;
      tc[i].v += tags[j].v;
      tc[i].vp += tags[j].v * (double)(tags[j].p - p);
      if (d == 0) {
        last_pos_finish = i;
      } else {
        last_neg_finish = i;
      }
    }
  }

  for (int i = 0; i < n; i++) {
    mask[i] = 0;
    if (tc[i].v < 0.000001) tc[i].v = 1.0;
    tc[i].position = tags[i].p + (int)floor(tc[i].vp / tc[i].v);
    centers[i] = tc[i].position;
  }

  qsort(tc, n, sizeof(double_index_t), cmp_double_index);

  int half = peak_size / 2;
  int pid = 1;
  int cap = 1024, np = 0;
  tss_peak_t *peaks = xmalloc(sizeof(tss_peak_t) * cap);
  size_t nlen = strlen(chrname) + 16;
  char *pname = xmalloc(nlen);

  for (int i = 0; i < n; i++) {
    unsigned int index = tc[i].index;
    double value = tc[i].v;
    int center = tc[i].position;
    if (value < min_count) break;
    char d = tags[index].d;
    if (!mask[index]) {
      int start = center - half;
      int end = start + peak_size;
      if (start < 1) start = 1;
      if (end > max_end) end = max_end;
      if (np == cap) {
        cap *= 2;
        peaks = xrealloc(peaks, sizeof(tss_peak_t) * cap);
      }
      tss_peak_t *pk = &peaks[np++];
      memset(pk, 0, sizeof(tss_peak_t));
      pk->chr = chr;
      pk->pid = pid;
      snprintf(pname, nlen, "%s-%d", chrname, pid);
      pid++;
      pk->hash = homer_hash(pname);
      pk->start = start;
      pk->end = end;
      pk->ref_pos = center;
      pk->tag_start = start;
      pk->tag_end = end;
      pk->strand = d;
      pk->v = value;
    }
    for (int j = index; j < n; j++) {
      if (centers[j] - center < min_dist) {
        if (d == tags[j].d) mask[j] = 1;
      } else {
        break;
      }
    }
    for (int j = index - 1; j >= 0; j--) {
      if (center - centers[j] < min_dist) {
        if (d == tags[j].d) mask[j] = 1;
      } else {
        break;
      }
    }
  }

  free(pname);
  free(tc);
  free(centers);
  free(mask);
  *npeaks = np;
  return peaks;
}

// Driver ----------------------------------------------------------------------

void tss_cluster_init(tss_result_t *res, tss_params_t *par, const tagdir_t *td) {
  memset(res, 0, sizeof(tss_result_t));
  res->total_tags = td->total_tags;

  // findPeaks.cpp main(); both thresholds are floats in PeakFinder
  float tag_thresh = (float)par->tag_thresh;
  float min_tag_thresh = tag_thresh;
  if (par->normalize_thresh) {
    tag_thresh *= td->total_tags / par->norm_total;
    min_tag_thresh = tag_thresh;
  }

  // PeakFinder::checkParameters
  long long gsize = par->gsize;
  if (td->gsize_estimate > 10 && td->gsize_estimate < gsize &&
      gsize == DEFAULT_GSIZE) {
    gsize = td->gsize_estimate;
    fprintf(stderr, "\t!!! Estimated genome size (from tag directory) is smaller than default\n");
    fprintf(stderr, "\t    genome size.  Using estimate (%lld) [to change specify -gsize]\n", gsize);
  }
  float tbp = td->total_tags / (double)gsize;
  tbp /= 2.0;
  res->tbp_tags = tbp;
  if (par->min_dist == 0) {
    par->min_dist = (int)floor(par->peak_size * FINDPEAKS_MINDIST_DEFAULT);
  }
  // PeakFinder::findPeaks
  if (min_tag_thresh < 0) min_tag_thresh = tbp * par->peak_size - 1.0;

  res->gsize = gsize;
  res->min_dist = par->min_dist;
  res->tag_thresh = tag_thresh;
  res->min_count = min_tag_thresh;
  // normalizePeakScore takes a float
  res->norm_factor = (float)(par->norm_total / td->total_tags);
  fprintf(stderr, "\tFinding peaks of size %d, no closer than %d\n",
      par->peak_size, par->min_dist);
}

// Of clusters with the same coordinates, keeps the one with the most tags
// (then the lowest peak number).
static int cmp_dup(const void *a, const void *b) {
  const tss_peak_t *pa = *(tss_peak_t *const *)a;
  const tss_peak_t *pb = *(tss_peak_t *const *)b;
  if (pa->strand != pb->strand) return pa->strand < pb->strand ? -1 : 1;
  if (pa->start != pb->start) return pa->start < pb->start ? -1 : 1;
  if (pa->end != pb->end) return pa->end < pb->end ? -1 : 1;
  if (pa->v != pb->v) return pa->v > pb->v ? -1 : 1;
  return pa->pid < pb->pid ? -1 : pa->pid > pb->pid;
}

static int drop_duplicates(tss_peak_t **arr, int n) {
  if (n < 2) return n;
  qsort(arr, n, sizeof(tss_peak_t *), cmp_dup);
  int m = 1;
  for (int i = 1; i < n; i++) {
    const tss_peak_t *p = arr[m - 1], *q = arr[i];
    if (q->strand == p->strand && q->start == p->start && q->end == p->end) continue;
    arr[m++] = arr[i];
  }
  return m;
}

void tss_cluster_chr(tss_result_t *res, const tss_params_t *par,
    const tagdir_t *td, int chr, const chrtags_t *ct) {
  const char *chrname = td->chr[chr];
  res->tags_used += ct->total_tags;

  // minTagThresh is passed on as a float
  int nput = 0;
  tss_peak_t *put = find_putative_peaks(ct, chr, chrname, par->peak_size,
      par->min_dist, (double)res->min_count, &nput);

  // PeakFinder::filterPeaks, whose "threshold2Use-000000.1" is really -0.1
  double threshold = res->tag_thresh;
  tss_peak_t **arr = xmalloc(sizeof(tss_peak_t *) * (nput ? nput : 1));
  int n = 0;
  for (int i = 0; i < nput; i++) {
    if (put[i].v >= threshold - 000000.1) {
      put[i].score = put[i].v;
      arr[n++] = &put[i];
    }
  }
  res->num_putative += n;
  order_by_keys(arr, n, 1);
  copy_into_library(arr, n);
  tss_sort_chr(arr, n);

  // findPeaks rounds this half size up
  int half1 = (par->peak_size + 1) / 2;
  tss_set_tag_size_ref_pos(arr, n, -1 * half1, half1);

  // PeakLibrary::filterLocalPeaks
  if (par->local_fold > 0) {
    int half = par->peak_size / 2;
    int half_local = par->local_size / 2;
    tss_set_tag_size_ref_pos(arr, n, -1 * half, half);
    tss_count_tags(arr, n, ct);
    for (int i = 0; i < n; i++) arr[i]->local_fold = arr[i]->cnt;
    tss_set_tag_size_ref_pos(arr, n, -1 * half_local, half_local);
    tss_count_tags(arr, n, ct);

    double peak_length = (double)par->peak_size;
    double local_length = (double)(par->local_size - par->peak_size);
    double factor = peak_length / local_length;
    double pseudo = 0.0;
    if (res->tbp_tags > 0.0) pseudo = 0.5;

    int ngood = 0;
    for (int i = 0; i < n; i++) {
      tss_peak_t *p = arr[i];
      // local_fold holds the first pass's peak count for now
      double ptv = p->local_fold;
      double ltv = p->cnt;
      res->num_local_checked++;
      ltv -= ptv;
      if (ltv < pseudo) ltv = pseudo;
      double ltadj = ltv * factor;
      double fold = ptv / ltadj;
      int fold_good = 0;
      if (par->local_fold > 0.000001) {
        if (fold > par->local_fold) fold_good = 1;
      } else {
        fold_good = 1;
      }
      int pt_int = (int)ptv;
      double pp = exp(homer_ilog_cumulative_poisson(pt_int, ltadj));
      int poisson_good = 0;
      if (par->poisson_local < 1.0) {
        if (pp < par->poisson_local) poisson_good = 1;
      } else {
        poisson_good = 1;
      }
      if (fold_good && poisson_good) {
        p->local_fold = fold;
        p->local_pvalue = pp;
        arr[ngood++] = p;
      }
    }
    res->num_local_filtered += n - ngood;
    n = ngood;
    order_by_keys(arr, n, 2);
    copy_into_library(arr, n);
    tss_sort_chr(arr, n);
  }

  // End of PeakFinder::findPeaks
  set_tag_size_fixed(arr, n);
  for (int i = 0; i < n; i++) {
    arr[i]->fix_start = arr[i]->tag_start;
    arr[i]->fix_end = arr[i]->tag_end;
  }
  tss_count_tags(arr, n, ct);
  for (int i = 0; i < n; i++) {
    arr[i]->v = arr[i]->cnt;
    arr[i]->count = arr[i]->v;
    arr[i]->v *= res->norm_factor;
  }

  // PeakLibrary::centerPeaks
  int half = (int)(par->peak_size / 2.0);
  tss_set_tag_size_ref_pos(arr, n, -half - TSS_FRAGMENT_LENGTH,
      half + TSS_FRAGMENT_LENGTH);
  tss_add_tag_library(arr, n, ct);
  for (int i = 0; i < n; i++) tss_center_peak(arr[i], TSS_FRAGMENT_LENGTH);
  tss_free_peak_tags(arr, n);

  // PeakLibrary::analyzeTSSpattern
  tss_set_tag_size_ref_pos(arr, n, -half - TSS_FRAGMENT_LENGTH,
      half + TSS_FRAGMENT_LENGTH);
  tss_add_tag_library(arr, n, ct);
  for (int i = 0; i < n; i++) analyze_tss_pattern(arr[i]);
  tss_free_peak_tags(arr, n);

  // ChrPeaks::checkForOutOfBoundsCoordinates
  int max_p = (int)ct->apparent_size;
  for (int i = 0; i < n; i++) {
    tss_peak_t *p = arr[i];
    if (p->start < 1) p->start = 1;
    if (p->end < 1) p->end = 1;
    if (p->start > max_p) p->start = max_p;
    if (p->end > max_p) p->end = max_p;
  }

  if (fixed(FIX_DUPS)) n = drop_duplicates(arr, n);

  if (res->npeaks + n > res->cap) {
    while (res->npeaks + n > res->cap) res->cap = res->cap ? res->cap * 2 : 4096;
    res->peaks = xrealloc(res->peaks, sizeof(tss_peak_t) * res->cap);
  }
  for (int i = 0; i < n; i++) res->peaks[res->npeaks++] = *arr[i];

  free(arr);
  free(put);
}

void tss_cluster_finish(tss_result_t *res, const tss_params_t *par,
    const tagdir_t *td) {
  (void)td;
  // PeakFinder::approxFdrTable does not halve tbp for separate strands, but
  // the expected tags per peak uses half the peak size. Both are floats.
  res->tbp = res->tags_used / ((double)res->gsize);
  res->tpp = res->tbp * ((double)par->peak_size / 2.0);

  int n = res->npeaks;
  tss_peak_t **arr = xmalloc(sizeof(tss_peak_t *) * (n ? n : 1));

  // Tags in peaks, summed in setDefaultPeakOrder() order
  for (int i = 0; i < n; i++) arr[i] = &res->peaks[i];
  order_by_keys(arr, n, 2);
  if (n > 1) qsort(arr, n, sizeof(tss_peak_t *), cmp_peaks_fixed);
  res->tags_in_peaks = 0.0;
  for (int i = 0; i < n; i++) res->tags_in_peaks += arr[i]->count;

  // PeakLibrary::print order
  for (int i = 0; i < n; i++) arr[i] = &res->peaks[i];
  order_by_keys(arr, n, 2);
  if (n > 1) qsort(arr, n, sizeof(tss_peak_t *), cmp_peak_output);
  tss_peak_t *sorted = xmalloc(sizeof(tss_peak_t) * (n ? n : 1));
  for (int i = 0; i < n; i++) sorted[i] = *arr[i];
  free(res->peaks);
  res->peaks = sorted;
  res->cap = n;
  free(arr);

  fprintf(stderr, "\tTags Used for cluster (less clonal tags) = %.1lf / %.1lf\n",
      res->tags_used, res->total_tags);
  fprintf(stderr, "\tExpected tags per peak = %lf (tbp = %lf)\n", res->tpp, res->tbp);
  fprintf(stderr, "\t%d peaks passed threshold\n", res->num_putative);
  if (par->local_fold > 0 && res->num_local_checked > 0) {
    int good = res->num_local_checked - res->num_local_filtered;
    fprintf(stderr, "\tLocal Background Filtering: %d of %d (%.2lf%% passed)\n",
        good, res->num_local_checked,
        100.0 * good / (double)res->num_local_checked);
  }
  fprintf(stderr, "\tTotal Peaks identified = %d\n", n);
}

// PeakFinder::print for -style tss with a manual threshold and no input. No
// threshold line, because HOMER's branch for it tests
// PEAKFINDER_FILTER_MODE_POISSON twice and can never run.
void tss_print_header(FILE *fp, const tss_result_t *res,
    const tss_params_t *par, const char *tagdir, const char *cmd) {
  fprintf(fp, "# HOMER Peaks\n");
  fprintf(fp, "# Peak finding parameters:\n");
  fprintf(fp, "# tag directory = %s\n", tagdir);
  fprintf(fp, "#\n");
  fprintf(fp, "# total peaks = %d\n", res->npeaks);
  fprintf(fp, "# peak size = %d\n", par->peak_size);
  fprintf(fp, "# peaks found separately for each strand\n");
  fprintf(fp, "# minimum distance between peaks = %d\n", res->min_dist);
  // tagAdjust*2, with tagAdjust = (int)(1/2)
  fprintf(fp, "# fragment length = %d\n", 0);
  fprintf(fp, "# genome size = %.0lld\n", res->gsize);
  fprintf(fp, "# Total tags = %.1lf\n", res->total_tags);
  fprintf(fp, "# Total tags in peaks = %.1lf\n", res->tags_in_peaks);
  double ratio = res->tags_in_peaks / res->total_tags * 100.0;
  fprintf(fp, "# Approximate IP efficiency = %.2lf%%\n", ratio);
  fprintf(fp, "# tags per bp = %.6f\n", res->tbp);
  fprintf(fp, "# expected tags per peak = %.3f\n", res->tpp);
  fprintf(fp, "# maximum tags considered per bp = %.1f\n", 0.0f);
  fprintf(fp, "# effective number of tags used for normalization = %.1f\n",
      par->norm_total);
  fprintf(fp, "# Peaks have been centered at maximum tag pile-up\n");
  // HOMER's branch for this line tests the Poisson mode twice and never runs.
  if (fixed(FIX_HEADER)) {
    fprintf(fp, "# Manual tag threshold = %.1f\n", res->tag_thresh);
  }
  fprintf(fp, "# number of putative peaks = %d\n", res->num_putative);
  if (par->local_fold > 0 || par->poisson_local < 1.0) {
    fprintf(fp, "#\n");
    fprintf(fp, "# size of region used for local filtering = %d\n", par->local_size);
    if (par->local_fold > 0) {
      fprintf(fp, "# Fold over local region required = %.2lf\n", par->local_fold);
    }
    if (par->poisson_local < 1.0) {
      fprintf(fp, "# Poisson p-value over local region required = %.2le\n",
          par->poisson_local);
    }
    fprintf(fp, "# Putative peaks filtered by local signal = %d\n",
        res->num_local_filtered);
  }
  fprintf(fp, "#\n# cmd = %s\n", cmd);
  fprintf(fp, "#\n# Column Headers:\n");
  fprintf(fp, "#PeakID\tchr\tstart\tend\tstrand\tNormalized Tag Count\tfocus ratio");
  fprintf(fp, "\tfindPeaks Score");
  if (par->local_fold > 0) fprintf(fp, "\tFold Change vs Local\tp-value vs Local");
  fprintf(fp, "\tDispersion Ratio\tPeriodic Ratio");
  fprintf(fp, "\n");
}

// Normalized tag count as Peak::print writes it
int tss_format_value(char *buf, size_t size, float v) {
  if (v < 1.0) return snprintf(buf, size, "%.3f", v);
  if (v < 10.0) return snprintf(buf, size, "%.2f", v);
  return snprintf(buf, size, "%.1f", v);
}

// Peak::print with the Peak::addData columns
void tss_print_peaks(FILE *fp, const tss_result_t *res,
    const tss_params_t *par, const tagdir_t *td) {
  int local = par->local_fold > 0;
  char vbuf[64];
  for (int i = 0; i < res->npeaks; i++) {
    const tss_peak_t *p = &res->peaks[i];
    const char *chr = td->chr[p->chr];
    char dir = p->strand == 1 ? '-' : '+';
    tss_format_value(vbuf, sizeof(vbuf), p->v);
    fprintf(fp, "%s-%d\t%s\t%d\t%d\t%c\t%s\t%.3f", chr, p->pid, chr,
        p->start, p->end, dir, vbuf, p->focus_ratio);
    fprintf(fp, "\t%f", p->score);
    if (local) fprintf(fp, "\t%.2lf\t%.2le", p->local_fold, p->local_pvalue);
    fprintf(fp, "\t%lf\t%lf\n", p->dispersion, p->periodic);
  }
}

typedef struct {
  const tss_result_t *res;
  const tss_params_t *par;
  const tagdir_t *td;
  tss_result_t *part;     // one per chromosome
  chrtags_t *ct;          // one per thread
} cluster_job_t;

static void cluster_task(void *arg, int chr, int worker) {
  cluster_job_t *j = arg;
  tss_result_t *part = &j->part[chr];
  *part = *j->res;
  part->peaks = NULL;
  part->npeaks = part->cap = 0;
  part->tags_used = 0.0;
  part->num_putative = part->num_local_filtered = part->num_local_checked = 0;
  tagdir_load_chr(j->td, chr, &j->ct[worker]);
  tss_cluster_chr(part, j->par, j->td, chr, &j->ct[worker]);
}

// Chromosomes are clustered in parallel and merged in chrcmp order, so the
// sums and the peak array come out as in the serial loop.
void tss_cluster_run(tss_result_t *res, tss_params_t *par, const tagdir_t *td) {
  tss_cluster_init(res, par, td);
  int nw = pool_workers(td->nchr);
  cluster_job_t j = {res, par, td,
    xcalloc(td->nchr ? td->nchr : 1, sizeof(tss_result_t)),
    xcalloc(nw, sizeof(chrtags_t))};
  long *size = tagdir_file_sizes(td);
  int *order = pool_order(size, td->nchr);
  pool_for(td->nchr, order, cluster_task, &j);
  for (int w = 0; w < nw; w++) chrtags_free(&j.ct[w]);
  for (int i = 0; i < td->nchr; i++) {
    tss_result_t *part = &j.part[i];
    res->tags_used += part->tags_used;
    res->num_putative += part->num_putative;
    res->num_local_checked += part->num_local_checked;
    res->num_local_filtered += part->num_local_filtered;
    if (res->npeaks + part->npeaks > res->cap) {
      while (res->npeaks + part->npeaks > res->cap) {
        res->cap = res->cap ? res->cap * 2 : 4096;
      }
      res->peaks = xrealloc(res->peaks, sizeof(tss_peak_t) * res->cap);
    }
    if (part->npeaks > 0) {
      memcpy(res->peaks + res->npeaks, part->peaks,
          sizeof(tss_peak_t) * part->npeaks);
    }
    res->npeaks += part->npeaks;
    free(part->peaks);
  }
  free(j.part);
  free(j.ct);
  free(size);
  free(order);
  tss_cluster_finish(res, par, td);
}

void tss_result_free(tss_result_t *res) {
  free(res->peaks);
  res->peaks = NULL;
  res->npeaks = res->cap = 0;
}
