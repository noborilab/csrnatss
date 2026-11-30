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
#include "homerutil.h"

// Chromosome ordering -------------------------------------------------------

typedef struct {
  char name[24];
  int index;
} chr_index_t;

static chr_index_t *chr_index = NULL;
static int chr_index_n = 0;

static int chr_index_cmp(const void *a, const void *b) {
  return strcmp(((const chr_index_t *)a)->name, ((const chr_index_t *)b)->name);
}

static void chr_index_add(const char *name, int index) {
  snprintf(chr_index[chr_index_n].name, sizeof(chr_index[0].name), "%s", name);
  chr_index[chr_index_n].index = index;
  chr_index_n++;
}

// The list is built exactly as in chrcmp(): chr0..chr100 with their
// _random, L, L_random, R and R_random variants, then a fixed tail.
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
  if (chr_index == NULL) chr_index_init();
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

// Hashing --------------------------------------------------------------------

unsigned int homer_hash(const char *str) {
  // Plain char, like HOMER, so a high-bit byte hashes the same way as the
  // HOMER binary built on the same platform.
  unsigned int hash = 5381;
  int c = *str++;
  while (c) {
    hash = ((hash << 5) + hash * 33) + c;
    c = *str++;
  }
  return hash;
}

// Field splitting and parsing ---------------------------------------------------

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

// sscanf("%d") skips leading white space, takes an optional sign and then
// digits. Up to nine digits cannot overflow an int, so only those are handled
// here; anything longer or unusual is left to sscanf itself.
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

// The fast path only accepts an unsigned integer of at most seven digits,
// optionally followed by a decimal point and zeros, which converts to float
// exactly. Other values (fractions, exponents, signs) go through sscanf("%f")
// so they round exactly as they do in HOMER.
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

// Poisson statistics (statistics.cpp) -----------------------------------------

// HOMER keeps these in single precision (gammln and factln return float), and
// the rounding matters for exact p-values. factln() caches its results; the
// cache does not change any value, so it is only allocated on first use.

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

static float *factln_cache = NULL;

static float factln(int nn) {
  if (nn < 0) {
    fprintf(stderr, "negative factorial %d\n", nn);
    return 0.0;
  } else if (nn <= 1) {
    return 0.0;
  } else if (nn <= HYPERGEO_CACHE_SIZE) {
    if (factln_cache == NULL) {
      factln_cache = calloc(HYPERGEO_CACHE_SIZE + 1, sizeof(float));
      if (factln_cache == NULL) return gammln(nn + 1.0);
    }
    float *a = factln_cache;
    return a[nn] ? a[nn] : (a[nn] = gammln(nn + 1.0));
  } else {
    return gammln(nn + 1.0);
  }
}

// The expression is kept as in HOMER: with Clang's default floating point
// contraction the multiply and the first subtraction fuse into one
// instruction (fnmsub on arm64), and HOMER's binary was built the same way.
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
