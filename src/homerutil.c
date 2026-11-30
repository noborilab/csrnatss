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
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "homerutil.h"

typedef struct {
  char name[24];
  int index;
} chr_index_t;

static chr_index_t *chr_index = NULL;
static int chr_index_n = 0;
static pthread_once_t chr_index_once = PTHREAD_ONCE_INIT;

static int chr_index_cmp(const void *a, const void *b) {
  return strcmp(((const chr_index_t *)a)->name, ((const chr_index_t *)b)->name);
}

static void chr_index_add(const char *name, int index) {
  snprintf(chr_index[chr_index_n].name, sizeof(chr_index[0].name), "%s", name);
  chr_index[chr_index_n].index = index;
  chr_index_n++;
}

// Built in the same order as the list in chrcmp().
static void chr_index_init(void) {
  static const char *tail[] = {
    "chrI", "chrII", "chrIII", "chrIV", "chrV", "chrVI", "chrVII", "chrVIII",
    "chrIX", "chrU", "chrU_random", "chrX", "chrX_random", "chrXI", "chrXII",
    "chrXIII", "chrXIV", "chrXV", "chrXVI", "chrXVII", "chrXVIII", "chrXIX",
    "chrY", "chrY_random", "chrZ", "chrZ_random", "chrM", "chrM_random",
    "chrMT", "chrMT_random", "chrUn", "chrUn_random", "genome", "null"
  };
  int ntail = (int)(sizeof(tail) / sizeof(tail[0]));
  chr_index = malloc(sizeof(chr_index_t) * (101 * 6 + ntail));
  if (chr_index == NULL) {
    fprintf(stderr, "[E::%s] Out of memory\n", __func__);
    exit(EXIT_FAILURE);
  }
  char tmp[24];
  int index = 1;
  for (int i = 0; i <= 100; i++) {
    snprintf(tmp, sizeof(tmp), "chr%d", i);         chr_index_add(tmp, index++);
    snprintf(tmp, sizeof(tmp), "chr%d_random", i);  chr_index_add(tmp, index++);
    snprintf(tmp, sizeof(tmp), "chr%dL", i);        chr_index_add(tmp, index++);
    snprintf(tmp, sizeof(tmp), "chr%dL_random", i); chr_index_add(tmp, index++);
    snprintf(tmp, sizeof(tmp), "chr%dR", i);        chr_index_add(tmp, index++);
    snprintf(tmp, sizeof(tmp), "chr%dR_random", i); chr_index_add(tmp, index++);
  }
  for (int i = 0; i < ntail; i++) chr_index_add(tail[i], index++);
  qsort(chr_index, chr_index_n, sizeof(chr_index_t), chr_index_cmp);
}

static int chr_index_search(const char *name) {
  pthread_once(&chr_index_once, chr_index_init);
  if (strlen(name) >= sizeof(chr_index[0].name)) return 0;
  chr_index_t key;
  snprintf(key.name, sizeof(key.name), "%s", name);
  chr_index_t *hit = bsearch(&key, chr_index, chr_index_n, sizeof(chr_index_t),
      chr_index_cmp);
  return hit == NULL ? 0 : hit->index;
}

int homer_chrcmp(const char *c1, const char *c2) {
  int sc = strcmp(c1, c2);
  if (sc == 0) return 0;
  int i1 = chr_index_search(c1);
  int i2 = chr_index_search(c2);
  if (i1 && i2) {
    if (i1 < i2) return -1;
    if (i1 > i2) return 1;
    return 0;
  } else if (i1) {
    return -1;
  } else if (i2) {
    return 1;
  }
  return sc;
}

unsigned int homer_hash(const char *str) {
  // Plain char as in HOMER, so high-bit bytes hash as they do there.
  unsigned int hash = 5381;
  int c = *str++;
  while (c) {
    hash = ((hash << 5) + hash * 33) + c;
    c = *str++;
  }
  return hash;
}

void homer_split(char *s, char **cols, int *ncols, int maxcols) {
  cols[0] = s;
  int n = 1;
  for (char *c = s; *c; c++) {
    if (*c == '\t') {
      *c = '\0';
      if (n < maxcols) cols[n] = c + 1;
      n++;
    } else if (*c == '\n' || *c == '\r') {
      *c = '\0';
    }
  }
  *ncols = n;
}

// Fast path for up to nine digits, which cannot overflow; the rest goes to
// sscanf().
void homer_scan_int(const char *s, int *out) {
  const char *c = s;
  int neg = 0;
  if (*c == '-') {
    neg = 1;
    c++;
  } else if (*c == '+') {
    c++;
  }
  int v = 0, nd = 0;
  while (*c >= '0' && *c <= '9' && nd < 10) {
    v = v * 10 + (*c - '0');
    c++;
    nd++;
  }
  if (nd > 0 && nd < 10) {
    *out = neg ? -v : v;
    return;
  }
  (void)sscanf(s, "%d", out);
}

// Fast path only for integers of up to seven digits (optionally with ".0"),
// which are exact in float; anything else must round as sscanf("%f") does.
void homer_scan_float(const char *s, float *out) {
  const char *c = s;
  int v = 0, nd = 0;
  while (*c >= '0' && *c <= '9' && nd < 8) {
    v = v * 10 + (*c - '0');
    c++;
    nd++;
  }
  if (nd > 0 && nd < 8) {
    if (*c == '.') {
      c++;
      while (*c == '0') c++;
    }
    if (*c == '\0') {
      *out = (float)v;
      return;
    }
  }
  (void)sscanf(s, "%f", out);
}

// statistics.cpp. gammln() and factln() return float as in HOMER, and that
// rounding shows in the p-values.

#define HYPERGEO_CACHE_SIZE 1000000

static float gammln(float xx) {
  double x, y, tmp, ser;
  static const double cof[6] = {76.18009172947146, -86.50532032941677,
    24.01409824083091, -1.231739572450155,
    0.1208650973866179e-2, -0.5396239384953e-5};
  int j;
  y = x = xx;
  tmp = x + 5.5;
  tmp -= (x + 0.5) * log(tmp);
  ser = 1.000000000190015;
  for (j = 0; j <= 5; j++) ser += cof[j] / ++y;
  return -tmp + log(2.5066282746310005 * ser / x);
}

// HOMER fills this cache on demand. Threads share it, so each entry is
// read and written atomically (as the float's bits, 0 meaning not yet
// computed); two threads may compute the same entry, with the same result.
static unsigned int *factln_cache = NULL;
static pthread_once_t factln_once = PTHREAD_ONCE_INIT;

static void factln_init(void) {
  factln_cache = calloc(HYPERGEO_CACHE_SIZE + 1, sizeof(unsigned int));
}

static float factln(int nn) {
  if (nn < 0) {
    fprintf(stderr, "negative factorial %d\n", nn);
    return 0.0;
  } else if (nn <= 1) {
    return 0.0;
  } else if (nn <= HYPERGEO_CACHE_SIZE) {
    pthread_once(&factln_once, factln_init);
    if (factln_cache == NULL) return gammln(nn + 1.0);
    unsigned int bits = __atomic_load_n(&factln_cache[nn], __ATOMIC_RELAXED);
    float v;
    if (bits) {
      memcpy(&v, &bits, sizeof(v));
      return v;
    }
    v = gammln(nn + 1.0);
    memcpy(&bits, &v, sizeof(v));
    __atomic_store_n(&factln_cache[nn], bits, __ATOMIC_RELAXED);
    return v;
  } else {
    return gammln(nn + 1.0);
  }
}

// Keep this expression as it is in HOMER, so that Clang fuses the multiply
// and the first subtraction (fnmsub on arm64) as it did when building HOMER.
double homer_log_poisson(int x, double lambda) {
  double rv = ((double)x) * log(lambda) - lambda - factln(x);
  return rv;
}

double homer_ilog_cumulative_poisson(int x, double lambda) {
  double P = 0.0;
  double diff = 1;
  int limit = (int)lambda * 10 + x;
  for (int i = x; i <= limit; i++) {
    double p = homer_log_poisson(i, lambda);
    if (i == x) {
      P = p;
    } else {
      diff = log(1 + exp(p - P));
      P += diff;
    }
    if (diff <= 0) break;
  }
  return P;
}
