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
#include <stdlib.h>
#include <string.h>
#include "ofile.h"
#include "pool.h"
#include "seqfreq.h"
#include "shape.h"
#include "util.h"

// tssUtils works in R, which evaluates each vector operation separately, so
// nothing here may be contracted into fused multiply-adds.
#pragma clang fp contract(off)
#pragma STDC FP_CONTRACT OFF

typedef struct {
  int p;
  double s;       // score at p
} pos_t;

typedef struct {
  int len;
  double w;
} lenw_t;

static int cmp_lenw(const void *a, const void *b) {
  const lenw_t *x = a, *y = b;
  return x->len < y->len ? -1 : x->len > y->len;
}

static int cmp_desc_w(const void *a, const void *b) {
  double x = ((const lenw_t *)a)->w, y = ((const lenw_t *)b)->w;
  return x > y ? -1 : x < y;
}

// A bigWig written by the pipeline holds each 5' end's tag sum as the
// bedGraph printed it ("%.2f", only above 0.05; tags_to_bedgraph.sh),
// times the library factor, in single precision (export.bw).
static double bw_score(double v, const shape_opts_t *o) {
  if (!o->bigwig) return v;
  char buf[64];
  snprintf(buf, sizeof(buf), "%.2f", v);
  double r = strtod(buf, NULL);
  if (!(r > 0.05)) return 0;
  return (double)(float)(r * o->scale);
}

// shannonEntropy() and simpsonDiversity(): scores below minScore dropped,
// p = s / sum, then -sum(p * log(p)) and 1 - sum(p^2), summed in order.
static void diversity(const pos_t *ps, int n, double min_score,
    double *shannon, double *simpson) {
  double s = 0;
  int any = 0;
  for (int i = 0; i < n; i++) {
    if (ps[i].s >= min_score) {
      s += ps[i].s;
      any = 1;
    }
  }
  *shannon = *simpson = NAN;
  if (!any || s <= 0) return;
  double h = 0, q = 0;
  for (int i = 0; i < n; i++) {
    if (!(ps[i].s >= min_score)) continue;
    double p = ps[i].s / s;
    double lp = log(p);
    double t = p * lp;
    h += t;
    double p2 = p * p;
    q += p2;
  }
  *shannon = -h;
  *simpson = 1 - q;
}

// calcPctiles(): the first position, in ascending coordinate whatever the
// strand, where cumsum(x) / sum(x) >= pct. Both sums run left to right, so
// the last ratio is exactly 1.
static int pctile(const pos_t *ps, int n, double total, double pct) {
  double c = 0;
  for (int i = 0; i < n; i++) {
    c += ps[i].s;
    if (c / total >= pct) return ps[i].p;
  }
  return 0;
}

static int is_pyr(char c) {
  return c == 'C' || c == 'T';
}

static int is_pur(char c) {
  return c == 'A' || c == 'G';
}

static char comp(char c) {
  switch (c) {
    case 'A': return 'T';
    case 'C': return 'G';
    case 'G': return 'C';
    case 'T': return 'A';
    default: return 'N';
  }
}

// Bases at -1 and +1 of a 5' end at p, in the region's direction
static void initiator(const shape_region_t *r, int p, char *m1, char *p1) {
  const char *s = r->seq;
  long off = (long)p - (r->start - 1);   // index of p in seq
  long len = (long)strlen(s);
  if (r->strand == 0) {
    *m1 = off - 1 >= 0 && off - 1 < len ? s[off - 1] : 'N';
    *p1 = off >= 0 && off < len ? s[off] : 'N';
  } else {
    *m1 = off + 1 >= 0 && off + 1 < len ? comp(s[off + 1]) : 'N';
    *p1 = off >= 0 && off < len ? comp(s[off]) : 'N';
  }
}

typedef struct {
  pos_t *pos;
  int npos, cappos;
  lenw_t *lw;
  int nlw, caplw;
} scratch_t;

static void one_region(const shape_opts_t *o, const shape_region_t *r,
    const chrtags_t *ct, scratch_t *sc, shape_row_t *row, int *pcts) {
  memset(row, 0, sizeof(*row));
  row->max_score = row->shannon = row->simpson = NAN;
  row->yr_frac = row->rp1_frac = NAN;
  row->med_len = row->len1_frac = row->len2_frac = row->srna_frac = NAN;
  for (int k = 0; k < o->npct; k++) pcts[k] = 0;
  if (ct == NULL || ct->n == 0) return;
  // First tag at or after the region's start
  int lo = 0, hi = ct->n;
  while (lo < hi) {
    int mid = (lo + hi) / 2;
    if (ct->tags[mid].p < r->start) lo = mid + 1; else hi = mid;
  }
  sc->npos = 0;
  sc->nlw = 0;
  double reads = 0, nfrag = 0, nsingle = 0;
  int i = lo;
  while (i < ct->n && ct->tags[i].p <= r->end) {
    int p = ct->tags[i].p;
    // All records at p on the region's strand, as (length, count)
    int first = sc->nlw;
    double sum = 0;
    for (; i < ct->n && ct->tags[i].p == p; i++) {
      const homer_tag_t *t = &ct->tags[i];
      if (t->d != r->strand || !(t->v > 0)) continue;
      if (sc->nlw == sc->caplw) {
        sc->caplw = sc->caplw ? sc->caplw * 2 : 256;
        sc->lw = xrealloc(sc->lw, sizeof(lenw_t) * sc->caplw);
      }
      sc->lw[sc->nlw].len = t->len;
      sc->lw[sc->nlw].w = t->v;
      sc->nlw++;
      sum += t->v;
    }
    if (sc->nlw == first) continue;
    // Fragments are (position, strand, length); records repeating one are
    // merged first.
    int m = sc->nlw - first;
    lenw_t *g = sc->lw + first;
    if (m > 1) qsort(g, m, sizeof(lenw_t), cmp_lenw);
    int k = 0;
    for (int j = 1; j < m; j++) {
      if (g[j].len == g[k].len) g[k].w += g[j].w;
      else g[++k] = g[j];
    }
    m = k + 1;
    sc->nlw = first + m;
    for (int j = 0; j < m; j++) {
      nfrag++;
      if (g[j].w == 1) nsingle++;
    }
    reads += sum;
    if (sc->npos == sc->cappos) {
      sc->cappos = sc->cappos ? sc->cappos * 2 : 256;
      sc->pos = xrealloc(sc->pos, sizeof(pos_t) * sc->cappos);
    }
    sc->pos[sc->npos].p = p;
    sc->pos[sc->npos].s = sum;
    sc->npos++;
  }
  if (sc->npos == 0) return;

  // Read features, from the raw counts
  row->reads = reads;
  row->npos = sc->npos;
  int top = 0;
  for (int j = 1; j < sc->npos; j++) {
    if (sc->pos[j].s > sc->pos[top].s) top = j;
  }
  row->top_frac = sc->pos[top].s / reads;
  row->frag_per_read = nfrag / reads;
  row->single_frac = nsingle / nfrag;
  int raw_top = sc->pos[top].p;
  if (r->seq != NULL) {
    double yr = 0, rp = 0;
    for (int j = 0; j < sc->npos; j++) {
      char m1, p1;
      initiator(r, sc->pos[j].p, &m1, &p1);
      if (is_pur(p1)) {
        rp += sc->pos[j].s;
        if (is_pyr(m1)) yr += sc->pos[j].s;
      }
    }
    row->yr_frac = yr / reads;
    row->rp1_frac = rp / reads;
  }

  // Shape, from the scores tssUtils would see
  int n = 0;
  for (int j = 0; j < sc->npos; j++) {
    double v = bw_score(sc->pos[j].s, o);
    if (v > 0) sc->pos[n++] = (pos_t){sc->pos[j].p, v};
  }
  if (n > 0) {
    row->has = 1;
    int mx = 0;   // which.max: the first maximum
    for (int j = 1; j < n; j++) {
      if (sc->pos[j].s > sc->pos[mx].s) mx = j;
    }
    row->max_pos = sc->pos[mx].p;
    row->max_score = sc->pos[mx].s;
    diversity(sc->pos, n, o->min_score, &row->shannon, &row->simpson);
    double total = 0;
    for (int j = 0; j < n; j++) total += sc->pos[j].s;
    for (int d = 0; d <= 10; d++) {
      row->dec[d] = pctile(sc->pos, n, total, d == 0 ? 1e-99 : d / 10.0);
    }
    for (int k = 0; k < o->npct; k++) pcts[k] = pctile(sc->pos, n, total, o->pct[k]);
  }

  // Initiator at the shape's maximum, or the raw one without a shape
  if (r->seq != NULL) {
    initiator(r, row->has ? row->max_pos : raw_top, &row->init_m1, &row->init_p1);
  }

  // Read lengths: tags without a length are left out
  double wl = 0;
  int nl = 0;
  for (int j = 0; j < sc->nlw; j++) {
    if (sc->lw[j].len < 0) continue;
    sc->lw[nl++] = sc->lw[j];
    wl += sc->lw[j].w;
  }
  if (nl > 0 && wl > 0) {
    qsort(sc->lw, nl, sizeof(lenw_t), cmp_lenw);
    int k = 0;
    for (int j = 1; j < nl; j++) {
      if (sc->lw[j].len == sc->lw[k].len) sc->lw[k].w += sc->lw[j].w;
      else sc->lw[++k] = sc->lw[j];
    }
    nl = k + 1;
    // Median of the reads' lengths, averaging the two middle ones when the
    // cumulative count reaches exactly half
    double c = 0;
    for (int j = 0; j < nl; j++) {
      c += sc->lw[j].w;
      if (c >= wl / 2) {
        row->med_len = c == wl / 2 && j + 1 < nl ?
            (sc->lw[j].len + sc->lw[j + 1].len) / 2.0 : sc->lw[j].len;
        break;
      }
    }
    double ws = 0;
    for (int j = 0; j < nl; j++) {
      int len = sc->lw[j].len;
      if (o->srna != NULL && len <= SHAPE_MAXLEN && o->srna[len]) ws += sc->lw[j].w;
    }
    row->srna_frac = ws / wl;
    qsort(sc->lw, nl, sizeof(lenw_t), cmp_desc_w);
    row->len1_frac = sc->lw[0].w / wl;
    row->len2_frac = (sc->lw[0].w + (nl > 1 ? sc->lw[1].w : 0)) / wl;
  }
}

void shape_regions(const shape_opts_t *o, const shape_region_t *regions,
    int n, const chrtags_t *ct, shape_row_t *rows, int *pcts) {
  scratch_t sc;
  memset(&sc, 0, sizeof(sc));
  for (int k = 0; k < n; k++) {
    one_region(o, &regions[k], ct, &sc, &rows[k], pcts + (size_t)k * o->npct);
  }
  free(sc.pos);
  free(sc.lw);
}

void shape_pct_name(char *buf, size_t n, double pct) {
  snprintf(buf, n, "pct%.15g", pct);
}

void shape_parse_pcts(const char *spec, double **pct, int *npct) {
  char *list = strdup(spec);
  int cap = 8, k = 0;
  double *v = xmalloc(sizeof(double) * cap);
  for (char *tok = strtok(list, ","); tok; tok = strtok(NULL, ",")) {
    char *end;
    double x = strtod(tok, &end);
    if (*end != '\0' || !(x > 0) || x > 1) {
      quit("Percentiles must be numbers in (0, 1]: %s", tok);
    }
    if (k == cap) v = xrealloc(v, sizeof(double) * (cap *= 2));
    v[k++] = x;
  }
  free(list);
  if (k == 0) quit("No percentiles given");
  *pct = v;
  *npct = k;
}

// "21-24" or "21,22,30-32"
char *shape_parse_sizes(const char *spec) {
  char *flags = xcalloc(SHAPE_MAXLEN + 1, 1);
  char *list = strdup(spec);
  for (char *tok = strtok(list, ","); tok; tok = strtok(NULL, ",")) {
    char *end;
    long a = strtol(tok, &end, 10), b = a;
    if (*end == '-') b = strtol(end + 1, &end, 10);
    if (*end != '\0' || a < 0 || b < a || b > SHAPE_MAXLEN) {
      quit("Read lengths must be integers or ranges such as 21-24: %s", tok);
    }
    for (long x = a; x <= b; x++) flags[x] = 1;
  }
  free(list);
  return flags;
}

// R writes -0 as 0 (the entropy of a single position).
static void put_num(FILE *fp, double v) {
  if (isnan(v)) fputs("\tNA", fp);
  else fprintf(fp, "\t%.15g", v == 0 ? 0.0 : v);
}

static const char *defs[][2] = {
  {"maxPos", "position with the highest score, the first (lowest coordinate) of ties"},
  {"maxScore", "that score: the sum of the 5' ends at maxPos (scaled as in the bigWig with -scale)"},
  {"shannon", "Shannon entropy -sum(p log p) of the position scores >= minScore, p = score / their sum"},
  {"simpson", "Simpson diversity 1 - sum(p^2) over the same scores"},
  {"pct<q>", "first position, in ascending coordinate on either strand, where the cumulative score reaches fraction q of the total"},
  {"reads", "reads (tag counts) with their 5' end in the region on its strand"},
  {"positions", "distinct 5' end positions of those reads"},
  {"topPositionFrac", "fraction of the reads at the position with the most reads"},
  {"initiatorM1", "base at -1 of maxPos in the region's direction (NA without a genome)"},
  {"initiatorP1", "base at +1 of maxPos, i.e. at maxPos itself"},
  {"YRFrac", "fraction of the reads whose 5' end has a pyrimidine (C/T) at -1 and a purine (A/G) at +1"},
  {"purineP1Frac", "fraction of the reads whose 5' end has a purine at +1"},
  {"medianLength", "median read length (the mean of the two middle lengths when the reads split evenly)"},
  {"topLengthFrac", "fraction of the reads with the commonest read length"},
  {"top2LengthFrac", "fraction of the reads with one of the two commonest read lengths"},
  {"sRNAFrac", "fraction of the reads whose length is in the small-RNA set"},
  {"fragmentsPerRead", "distinct fragments (position, strand, read length) per read"},
  {"singletonFragmentFrac", "fraction of those fragments seen exactly once"},
};

void shape_print_header(FILE *fp, const shape_opts_t *o, const char *lead,
    int extra) {
  fprintf(fp, "# TSS shape (as tssUtils' tssShape, minScore %.15g) and read features; "
      "NA where undefined (no reads, no genome, no read lengths)\n", o->min_score);
  for (size_t k = 0; k < sizeof(defs) / sizeof(defs[0]); k++) {
    fprintf(fp, "# %s: %s\n", defs[k][0], defs[k][1]);
  }
  if (extra) {
    fprintf(fp, "# dispersionRatio, periodicRatio: findPeaks' Dispersion Ratio and Periodic Ratio\n");
  }
  fprintf(fp, "%s\tmaxPos\tmaxScore\tshannon\tsimpson", lead);
  char nb[64];
  for (int k = 0; k < o->npct; k++) {
    shape_pct_name(nb, sizeof(nb), o->pct[k]);
    fprintf(fp, "\t%s", nb);
  }
  fprintf(fp, "\treads\tpositions\ttopPositionFrac\tinitiatorM1\tinitiatorP1"
      "\tYRFrac\tpurineP1Frac\tmedianLength\ttopLengthFrac\ttop2LengthFrac"
      "\tsRNAFrac\tfragmentsPerRead\tsingletonFragmentFrac");
  if (extra) fprintf(fp, "\tdispersionRatio\tperiodicRatio");
  fprintf(fp, "\n");
}

void shape_print_row(FILE *fp, const shape_opts_t *o, const shape_row_t *r,
    const int *pcts) {
  if (r->has) {
    fprintf(fp, "\t%d", r->max_pos);
    put_num(fp, r->max_score);
  } else {
    fprintf(fp, "\tNA\tNA");
  }
  put_num(fp, r->shannon);
  put_num(fp, r->simpson);
  for (int k = 0; k < o->npct; k++) {
    if (r->has) fprintf(fp, "\t%d", pcts[k]);
    else fprintf(fp, "\tNA");
  }
  if (r->reads > 0) {
    put_num(fp, r->reads);
    fprintf(fp, "\t%d", r->npos);
    put_num(fp, r->top_frac);
  } else {
    fprintf(fp, "\t0\t0\tNA");
  }
  if (r->init_m1) fprintf(fp, "\t%c\t%c", r->init_m1, r->init_p1);
  else fprintf(fp, "\tNA\tNA");
  put_num(fp, r->yr_frac);
  put_num(fp, r->rp1_frac);
  put_num(fp, r->med_len);
  put_num(fp, r->len1_frac);
  put_num(fp, r->len2_frac);
  put_num(fp, r->srna_frac);
  put_num(fp, r->reads > 0 ? r->frag_per_read : NAN);
  put_num(fp, r->reads > 0 ? r->single_frac : NAN);
}

// The `shape` command -----------------------------------------------------------

typedef struct {
  char *chr, *name, *score;
  int start0, end;        // BED coordinates
  char strand;            // 0, 1, or -1 for neither
} bed_t;

static void usage_shape(FILE *fp) {
  fprintf(fp,
    "Usage: csrnatss shape <tag directory> [<tag directory> ...] -regions <bed> [options]\n"
    "\n"
    "TSS shape of each region in each library as tssUtils' tssShapeFromBigWig\n"
    "computes it, from the 5' ends in the tag directories, plus read features.\n"
    "Writes <prefix>.shape.txt and, with -thick, BED files like the ones the\n"
    "csRNA-seq pipeline's annotation writes.\n"
    "\n"
    "Options:\n"
    "  -regions <bed>          regions (BED6, strand + or -), e.g. tss.final.bed\n"
    "  -o <prefix>             output prefix (default: out)\n"
    "  -scale <f>[,<f>...]     one factor per library: scores are the bigWig's\n"
    "                          (two-decimal counts times f, single precision)\n"
    "  -normFactors <file>     take the factors from the pipeline's\n"
    "                          norm_factors.txt (mult.per.million by sample,\n"
    "                          the tag directory's name)\n"
    "  -minScore <#>           entropy and diversity ignore lower scores (0.5)\n"
    "  -percentiles <q,...>    reported percentiles (1e-99,0.1,0.2,0.5,0.8,0.9,1)\n"
    "  -thick <list>           BED files to write: qA_qB (thick from the A/10 to\n"
    "                          the B/10 percentile), qA (one base), max and median\n"
    "                          (the cross-library peak, also as .size1 files)\n"
    "  -cpm <table> [-minCPM <#>] per-library thick BEDs only for regions whose\n"
    "                          value in the library's column is >= minCPM (1)\n"
    "  -genome <fasta>         genome for the initiator features\n"
    "  -srnaSizes <list>       read lengths counted as small RNA (21-24)\n"
    "  -cpu <#>                threads, one chromosome each (default 1)\n"
    "  -z, -gzip               gzip every output file\n");
}

static bed_t *read_bed(const char *path, int *n) {
  FILE *fp = fopen(path, "r");
  if (fp == NULL) quit("Could not open %s", path);
  int cap = 1024, k = 0;
  bed_t *b = xmalloc(sizeof(bed_t) * cap);
  char *line = NULL;
  size_t lcap = 0;
  ssize_t got;
  while ((got = getline(&line, &lcap, fp)) != -1) {
    while (got > 0 && (line[got - 1] == '\n' || line[got - 1] == '\r')) line[--got] = '\0';
    if (got == 0 || line[0] == '#' || strncmp(line, "track", 5) == 0 ||
        strncmp(line, "browser", 7) == 0) continue;
    char *f[6];
    int nf = 0;
    char *save = NULL;
    for (char *t = strtok_r(line, "\t", &save); t && nf < 6; t = strtok_r(NULL, "\t", &save)) {
      f[nf++] = t;
    }
    if (nf < 6) quit("%s: regions need six BED columns (chr, start, end, name, score, strand)", path);
    if (k == cap) b = xrealloc(b, sizeof(bed_t) * (cap *= 2));
    b[k].chr = strdup(f[0]);
    b[k].start0 = atoi(f[1]);
    b[k].end = atoi(f[2]);
    b[k].name = strdup(f[3]);
    b[k].score = strdup(f[4]);
    b[k].strand = strcmp(f[5], "+") == 0 ? 0 : strcmp(f[5], "-") == 0 ? 1 : -1;
    k++;
  }
  free(line);
  fclose(fp);
  *n = k;
  return b;
}

// Splits a tab-separated line in place
static int split_tabs(char *s, char **f, int max) {
  int n = 0;
  f[n++] = s;
  for (char *c = s; *c; c++) {
    if (*c == '\n' || *c == '\r') {
      *c = '\0';
      break;
    }
    if (*c == '\t') {
      *c = '\0';
      if (n < max) f[n++] = c + 1;
    }
  }
  return n;
}

// norm_factors.txt: mult.per.million of the row whose "sample" is name
static double norm_factor(const char *path, const char *name) {
  FILE *fp = fopen(path, "r");
  if (fp == NULL) quit("Could not open %s", path);
  char *line = NULL;
  size_t cap = 0;
  char *f[64];
  int cs = -1, cm = -1, first = 1;
  double v = NAN;
  while (getline(&line, &cap, fp) != -1) {
    int nf = split_tabs(line, f, 64);
    if (first) {
      for (int i = 0; i < nf; i++) {
        if (strcmp(f[i], "sample") == 0) cs = i;
        if (strcmp(f[i], "mult.per.million") == 0) cm = i;
      }
      if (cs < 0 || cm < 0) quit("%s lacks the sample and mult.per.million columns", path);
      first = 0;
      continue;
    }
    if (nf > cs && nf > cm && strcmp(f[cs], name) == 0) v = strtod(f[cm], NULL);
  }
  free(line);
  fclose(fp);
  if (isnan(v)) quit("%s has no factor for %s", path, name);
  return v;
}

typedef struct {
  char *name;
  double v;
} named_t;

static int cmp_named(const void *a, const void *b) {
  return strcmp(((const named_t *)a)->name, ((const named_t *)b)->name);
}

// One column of a table with a header line, keyed by its first column
static named_t *read_column(const char *path, const char *col, int *n) {
  FILE *fp = fopen(path, "r");
  if (fp == NULL) quit("Could not open %s", path);
  char *line = NULL;
  size_t cap = 0;
  int ncol = 0, c = -1, k = 0, ncap = 1024;
  char **f = NULL;
  named_t *out = xmalloc(sizeof(named_t) * ncap);
  int first = 1;
  while (getline(&line, &cap, fp) != -1) {
    int need = 1;
    for (char *s = line; *s; s++) need += *s == '\t';
    if (need > ncol) {
      ncol = need;
      f = xrealloc(f, sizeof(char *) * ncol);
    }
    int nf = split_tabs(line, f, ncol);
    if (first) {
      for (int i = 1; i < nf; i++) if (strcmp(f[i], col) == 0) c = i;
      if (c < 0) quit("%s has no column %s", path, col);
      first = 0;
      continue;
    }
    if (nf <= c) continue;
    if (k == ncap) out = xrealloc(out, sizeof(named_t) * (ncap *= 2));
    out[k].name = strdup(f[0]);
    out[k].v = strtod(f[c], NULL);
    k++;
  }
  free(f);
  free(line);
  fclose(fp);
  qsort(out, k, sizeof(named_t), cmp_named);
  *n = k;
  return out;
}

typedef struct {
  const shape_opts_t *o;
  const tagdir_t *td;
  const char *const *gchr;   // chromosome of each group
  const int *gfirst;         // group boundaries in regs
  const shape_region_t *regs;
  shape_row_t *rows;
  int *pcts;
  chrtags_t *ct;             // one per thread
} shape_job_t;

static void shape_group(void *arg, int g, int worker) {
  shape_job_t *j = arg;
  int lo = j->gfirst[g], hi = j->gfirst[g + 1];
  const chrtags_t *ct = NULL;
  for (int k = 0; k < j->td->nchr; k++) {
    if (strcmp(j->td->chr[k], j->gchr[g]) == 0) {
      tagdir_load_chr(j->td, k, &j->ct[worker]);
      ct = &j->ct[worker];
      break;
    }
  }
  shape_regions(j->o, j->regs + lo, hi - lo, ct, j->rows + lo,
      j->pcts + (size_t)lo * j->o->npct);
}

// Sorting regions by chromosome happens on the main thread only.
static const bed_t *sort_bed;

static int cmp_bed_chr(const void *a, const void *b) {
  int x = *(const int *)a, y = *(const int *)b;
  int c = strcmp(sort_bed[x].chr, sort_bed[y].chr);
  if (c) return c;
  return x < y ? -1 : x > y;
}

// Outputs, gzipped with -z
static int shape_gz;
static ofile_t *open_files[64];

static FILE *open_w(const char *prefix, const char *suffix) {
  size_t len = strlen(prefix) + strlen(suffix) + 4;
  char *path = xmalloc(len);
  snprintf(path, len, "%s%s%s", prefix, suffix, shape_gz ? ".gz" : "");
  ofile_t *o = ofile_open(path, shape_gz);
  free(path);
  for (int k = 0; k < 64; k++) {
    if (open_files[k] == NULL) {
      open_files[k] = o;
      return ofile_fp(o);
    }
  }
  quit("Too many open outputs");
}

static void close_w(FILE *fp) {
  for (int k = 0; k < 64; k++) {
    if (open_files[k] != NULL && ofile_fp(open_files[k]) == fp) {
      ofile_close(open_files[k], NULL, NULL);
      open_files[k] = NULL;
      return;
    }
  }
}

// R's round() of a median, which is a whole number or one half: halves go
// to the even neighbour.
static long round_half_even(double x) {
  double f = floor(x);
  if (x - f != 0.5) return (long)floor(x + 0.5);
  long lf = (long)f;
  return lf % 2 == 0 ? lf : lf + 1;
}

static int cmp_int(const void *a, const void *b) {
  int x = *(const int *)a, y = *(const int *)b;
  return x < y ? -1 : x > y;
}

// export.bed of tssThickBED(): BED8, thickStart written 0-based like start
static void put_thick(FILE *fp, const bed_t *b, long s, long e, long ts, long te) {
  fprintf(fp, "%s\t%ld\t%ld\t%s\t%s\t%c\t%ld\t%ld\n", b->chr, s - 1, e, b->name,
      b->score, b->strand == 1 ? '-' : '+', ts - 1, te);
}

int cmd_shape(int argc, char **argv, const char *cmd) {
  (void)cmd;
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
    usage_shape(argc < 2 ? stderr : stdout);
    return argc < 2 ? EXIT_FAILURE : EXIT_SUCCESS;
  }
  const char *regions = NULL, *prefix = "out", *scales = NULL, *nfile = NULL;
  const char *pspec = "1e-99,0.1,0.2,0.5,0.8,0.9,1", *thick = NULL;
  const char *cpmfile = NULL, *fasta = NULL, *sizes = "21-24";
  double min_score = 0.5, min_cpm = 1;
  const char **dirs = xmalloc(sizeof(char *) * argc);
  int ndirs = 0;
  for (int i = 1; i < argc; i++) {
    const char *a = argv[i];
    const char **dst = NULL;
    if (a[0] != '-') {
      dirs[ndirs++] = a;
      continue;
    }
    if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
      usage_shape(stdout);
      return EXIT_SUCCESS;
    }
    if (strcmp(a, "-z") == 0 || strcmp(a, "-gzip") == 0) {
      shape_gz = 1;
      continue;
    }
    if (strcmp(a, "-regions") == 0) dst = &regions;
    else if (strcmp(a, "-o") == 0) dst = &prefix;
    else if (strcmp(a, "-scale") == 0) dst = &scales;
    else if (strcmp(a, "-normFactors") == 0) dst = &nfile;
    else if (strcmp(a, "-percentiles") == 0) dst = &pspec;
    else if (strcmp(a, "-thick") == 0) dst = &thick;
    else if (strcmp(a, "-cpm") == 0) dst = &cpmfile;
    else if (strcmp(a, "-genome") == 0) dst = &fasta;
    else if (strcmp(a, "-srnaSizes") == 0) dst = &sizes;
    if (i + 1 >= argc) quit("Missing value for %s", a);
    if (dst != NULL) {
      *dst = argv[++i];
    } else if (strcmp(a, "-minScore") == 0) {
      min_score = strtod(argv[++i], NULL);
    } else if (strcmp(a, "-minCPM") == 0) {
      min_cpm = strtod(argv[++i], NULL);
    } else if (strcmp(a, "-cpu") == 0) {
      pool_set_threads(argv[++i]);
    } else {
      quit("Unknown option: %s (see csrnatss shape -h)", a);
    }
  }
  if (ndirs == 0) quit("No tag directory given");
  if (regions == NULL) quit("-regions is required");
  if (scales && nfile) quit("Give -scale or -normFactors, not both");

  shape_opts_t o;
  memset(&o, 0, sizeof(o));
  o.min_score = min_score;
  double *pct;
  shape_parse_pcts(pspec, &pct, &o.npct);
  o.pct = pct;
  char *srna = shape_parse_sizes(sizes);
  o.srna = srna;

  // Library names and factors
  char **names = xmalloc(sizeof(char *) * ndirs);
  double *scale = xmalloc(sizeof(double) * ndirs);
  for (int d = 0; d < ndirs; d++) {
    size_t len = strlen(dirs[d]);
    while (len > 1 && dirs[d][len - 1] == '/') len--;
    const char *base = dirs[d];
    for (size_t k = 0; k < len; k++) if (dirs[d][k] == '/' && k + 1 < len) base = dirs[d] + k + 1;
    names[d] = strndup(base, len - (base - dirs[d]));
    scale[d] = 1;
  }
  if (scales) {
    char *list = strdup(scales);
    int k = 0;
    for (char *t = strtok(list, ","); t; t = strtok(NULL, ",")) {
      if (k >= ndirs) quit("-scale has more factors than tag directories");
      scale[k++] = strtod(t, NULL);
    }
    free(list);
    if (k != ndirs) quit("-scale needs one factor per tag directory");
  }
  if (nfile) {
    for (int d = 0; d < ndirs; d++) scale[d] = norm_factor(nfile, names[d]);
  }
  o.bigwig = scales != NULL || nfile != NULL;

  // -thick: qA_qB and qA per library, max and median across them
  int nspec = 0, want_max = 0, want_med = 0;
  int (*spec)[2] = xmalloc(sizeof(int[2]) * 32);
  char (*spec_name)[16] = xmalloc(16 * 32);
  if (thick) {
    char *list = strdup(thick);
    for (char *t = strtok(list, ","); t; t = strtok(NULL, ",")) {
      if (strcmp(t, "max") == 0) {
        want_max = 1;
      } else if (strcmp(t, "median") == 0) {
        want_med = 1;
      } else if (nspec < 32 && t[0] == 'q' && t[1] >= '1' && t[1] <= '9' &&
          (t[2] == '\0' || (t[2] == '_' && t[3] == 'q' && t[4] >= t[1] &&
                            t[4] <= '9' && t[5] == '\0'))) {
        spec[nspec][0] = t[1] - '0';
        spec[nspec][1] = t[2] ? t[4] - '0' : t[1] - '0';
        snprintf(spec_name[nspec], 16, "%s", t);
        nspec++;
      } else {
        quit("Unknown -thick item: %s (qA_qB, qA, max or median)", t);
      }
    }
    free(list);
  }

  // Regions, grouped by chromosome
  int n;
  bed_t *bed = read_bed(regions, &n);
  int *ord = xmalloc(sizeof(int) * (n ? n : 1));
  for (int i = 0; i < n; i++) ord[i] = i;
  sort_bed = bed;
  if (n > 1) qsort(ord, n, sizeof(int), cmp_bed_chr);
  int ng = 0;
  int *gfirst = xmalloc(sizeof(int) * (n + 1));
  const char **gchr = xmalloc(sizeof(char *) * (n ? n : 1));
  for (int i = 0; i < n; i++) {
    if (i == 0 || strcmp(bed[ord[i]].chr, bed[ord[i - 1]].chr) != 0) {
      gfirst[ng] = i;
      gchr[ng++] = bed[ord[i]].chr;
    }
  }
  gfirst[ng] = n;
  shape_region_t *regs = xcalloc(n ? n : 1, sizeof(shape_region_t));
  int nskip = 0;
  for (int i = 0; i < n; i++) {
    const bed_t *b = &bed[ord[i]];
    regs[i].start = b->start0 + 1;
    regs[i].end = b->end;
    regs[i].strand = b->strand < 0 ? 0 : b->strand;
    // Neither strand: no reads are taken (an empty range)
    if (b->strand < 0) {
      regs[i].end = regs[i].start - 1;
      nskip++;
    }
  }
  if (nskip) warn("%d regions without a + or - strand are left NA", nskip);
  char **seqs = NULL;
  if (fasta) {
    seqs = xcalloc(n ? n : 1, sizeof(char *));
    seq_region_t *sr = xmalloc(sizeof(seq_region_t) * (n ? n : 1));
    for (int i = 0; i < n; i++) {
      sr[i].chr = bed[ord[i]].chr;
      sr[i].start = regs[i].start - 1;
      sr[i].end = regs[i].end + 1;
      sr[i].strand = 0;
      sr[i].id = i;
    }
    if (seqfreq_extract_plain(fasta, sr, n, seqs) != 0) quit("Could not read %s", fasta);
    for (int i = 0; i < n; i++) regs[i].seq = seqs[i];
    free(sr);
  }

  // Each library, its chromosomes in parallel
  shape_row_t *rows = xmalloc(sizeof(shape_row_t) * (size_t)(n ? n : 1) * ndirs);
  int *pcts = xmalloc(sizeof(int) * (size_t)(n ? n : 1) * ndirs * o.npct);
  long *weight = xmalloc(sizeof(long) * (ng ? ng : 1));
  for (int g = 0; g < ng; g++) weight[g] = gfirst[g + 1] - gfirst[g];
  int *gorder = pool_order(weight, ng);
  for (int d = 0; d < ndirs; d++) {
    tagdir_t *td = tagdir_open(dirs[d]);
    shape_opts_t od = o;
    od.scale = scale[d];
    int nw = pool_workers(ng);
    shape_job_t j = {&od, td, gchr, gfirst, regs, rows + (size_t)d * n,
      pcts + (size_t)d * n * o.npct, xcalloc(nw, sizeof(chrtags_t))};
    pool_for(ng, gorder, shape_group, &j);
    for (int w = 0; w < nw; w++) chrtags_free(&j.ct[w]);
    free(j.ct);
    tagdir_free(td);
  }

  // <prefix>.shape.txt, in the order of the regions file
  int *pos = xmalloc(sizeof(int) * (n ? n : 1));   // region -> sorted index
  for (int i = 0; i < n; i++) pos[ord[i]] = i;
  FILE *fp = open_w(prefix, ".shape.txt");
  shape_print_header(fp, &o, "chr\tstart\tend\tname\tstrand\tsample", 0);
  for (int r = 0; r < n; r++) {
    const bed_t *b = &bed[r];
    for (int d = 0; d < ndirs; d++) {
      size_t k = (size_t)d * n + pos[r];
      fprintf(fp, "%s\t%d\t%d\t%s\t%c\t%s", b->chr, b->start0, b->end, b->name,
          b->strand == 1 ? '-' : b->strand == 0 ? '+' : '.', names[d]);
      shape_print_row(fp, &o, &rows[k], pcts + k * o.npct);
      fprintf(fp, "\n");
    }
  }
  close_w(fp);

  // Per-library thick BEDs (run_annotation.R: span from the 1e-99 to the 1
  // percentile, thick between the two given ones)
  for (int d = 0; d < ndirs && nspec > 0; d++) {
    named_t *cpm = NULL;
    int ncpm = 0;
    if (cpmfile) cpm = read_column(cpmfile, names[d], &ncpm);
    for (int t = 0; t < nspec; t++) {
      char suffix[512];
      snprintf(suffix, sizeof(suffix), ".%s.thick_%s.bed", names[d], spec_name[t]);
      FILE *ft = open_w(prefix, suffix);
      for (int r = 0; r < n; r++) {
        const shape_row_t *row = &rows[(size_t)d * n + pos[r]];
        if (!row->has) continue;
        if (cpm) {
          named_t key = {bed[r].name, 0};
          named_t *hit = bsearch(&key, cpm, ncpm, sizeof(named_t), cmp_named);
          if (hit == NULL || !(hit->v >= min_cpm)) continue;
        }
        put_thick(ft, &bed[r], row->dec[0], row->dec[10],
            row->dec[spec[t][0]], row->dec[spec[t][1]]);
      }
      close_w(ft);
    }
    for (int k = 0; k < ncpm; k++) free(cpm[k].name);
    free(cpm);
  }

  // aggregateTSSShape(): the maximum of the library with the highest
  // maxScore (the first such library), or the median maximum
  for (int m = 0; m < 2; m++) {
    if (m == 0 ? !want_max : !want_med) continue;
    FILE *f1 = open_w(prefix, m == 0 ? ".thick_max.bed" : ".thick_median.bed");
    FILE *f2 = open_w(prefix, m == 0 ? ".thick_max.size1.bed" : ".thick_median.size1.bed");
    int *mp = xmalloc(sizeof(int) * ndirs);
    int nna = 0;
    for (int r = 0; r < n; r++) {
      long p = 0;
      int have = 0;
      if (m == 0) {
        double best = 0;
        for (int d = 0; d < ndirs; d++) {
          const shape_row_t *row = &rows[(size_t)d * n + pos[r]];
          if (row->has && (!have || row->max_score > best)) {
            best = row->max_score;
            p = row->max_pos;
            have = 1;
          }
        }
      } else {
        int k = 0;
        for (int d = 0; d < ndirs; d++) {
          const shape_row_t *row = &rows[(size_t)d * n + pos[r]];
          if (row->has) mp[k++] = row->max_pos;
        }
        if (k > 0) {
          qsort(mp, k, sizeof(int), cmp_int);
          double med = k % 2 ? mp[k / 2] : (mp[k / 2 - 1] + (double)mp[k / 2]) / 2;
          p = round_half_even(med);
          have = 1;
        }
      }
      if (!have) {
        nna++;
        continue;
      }
      put_thick(f1, &bed[r], bed[r].start0 + 1, bed[r].end, p, p);
      put_thick(f2, &bed[r], p, p, p, p);
    }
    if (nna) warn("%d regions without signal in any library are left out of the %s BED files",
        nna, m == 0 ? "max" : "median");
    free(mp);
    close_w(f1);
    close_w(f2);
  }

  for (int i = 0; i < n; i++) {
    free(bed[i].chr);
    free(bed[i].name);
    free(bed[i].score);
    if (seqs) free(seqs[i]);
  }
  for (int d = 0; d < ndirs; d++) free(names[d]);
  free(seqs);
  free(bed);
  free(ord);
  free(pos);
  free(gfirst);
  free(gchr);
  free(regs);
  free(rows);
  free(pcts);
  free(weight);
  free(gorder);
  free(names);
  free(scale);
  free(spec);
  free(spec_name);
  free(srna);
  free(pct);
  free(dirs);
  return EXIT_SUCCESS;
}
