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

#include <pthread.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include "compat.h"
#include "homerutil.h"
#include "pool.h"
#include "seqfreq.h"
#include "util.h"

// SeqTag.h
#define MAX_SEQ_EXTRACT_BUFFER 50000000
// SeqTag.cpp BUFFER
#define EXTRACT_BUFFER 100000

typedef struct {
  int length;
  double (*freq)[4];
  double (*difreq)[16];
  double *totals;
  double *ditotals;
  int nseq;
} nucfreq_t;

static int mono_index(char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return -1;
  }
}

// NucleotideFreq::addSequence with weight 1, minus the unused GC statistics.
static void nucfreq_add(nucfreq_t *nf, const char *seq) {
  int len = (int)strlen(seq);
  int cur = len > nf->length ? nf->length : len;
  nf->nseq++;
  for (int i = 0; i < len; i++) {
    int index = mono_index(seq[i]);
    if (index < 0) continue;
    if (i < cur) {
      nf->freq[i][index] += 1.0;
      nf->totals[i] += 1.0;
    }
    if (i < len - 1) {
      int j = mono_index(seq[i + 1]);
      if (j > -1 && i < cur) {
        nf->difreq[i][index * 4 + j] += 1.0;
        nf->ditotals[i] += 1.0;
      }
    }
  }
}

// cleanUpSeq and revopp in SeqTag.cpp
static void clean_up_seq(char *seq) {
  for (char *c = seq; *c; c++) {
    if (*c > 47 && *c < 58) {
    } else if (*c == 'a') {
      *c = 'A';
    } else if (*c == 'c') {
      *c = 'C';
    } else if (*c == 'g') {
      *c = 'G';
    } else if (*c == 't') {
      *c = 'T';
    } else if (*c == 'n') {
      *c = 'N';
    } else if (*c != 'A' && *c != 'C' && *c != 'G' && *c != 'T') {
      *c = 'N';
    }
  }
}

static char complement(char c) {
  switch (c) {
    case 'A': case 'a': return 'T';
    case 'C': case 'c': return 'G';
    case 'G': case 'g': return 'C';
    case 'T': case 't': return 'A';
    default: return 'N';
  }
}

static void revopp(char *seq) {
  int len = (int)strlen(seq);
  int mid = (int)((((double)len) / 2.0) + 0.5);
  if (seq[0] > 47 && seq[0] < 58) {
    for (int i = 0; i < mid; i++) {
      int r = len - 1 - i;
      char tmp = seq[r];
      seq[r] = seq[i];
      seq[i] = tmp;
    }
    return;
  }
  for (int i = 0; i < mid; i++) {
    int r = len - 1 - i;
    char here = complement(seq[r]);
    char there = complement(seq[i]);
    seq[i] = here;
    seq[r] = there;
  }
}

// ChrPeaks::extractSequence --------------------------------------------------

typedef struct {
  char *s;
  long len, cap;
} sbuf_t;

static void sbuf_reserve(sbuf_t *b, long n) {
  if (n + 1 <= b->cap) return;
  long cap = b->cap ? b->cap : 1 << 16;
  while (cap < n + 1) cap *= 2;
  b->s = xrealloc(b->s, cap);
  b->cap = cap;
}

// fork and join, if set, let chromosomes be extracted in parallel: each
// gets a fresh accumulator from fork, which join adds to data and frees.
// Without them the sequences reach fn one at a time, in order.
typedef struct {
  void (*fn)(void *data, const seq_region_t *r, const char *seq);
  void *data;
  void *(*fork)(void *data);
  void (*join)(void *data, void *part);
} sink_t;

static void emit(sink_t *sink, sbuf_t *b2, const seq_region_t *r) {
  clean_up_seq(b2->s);
  if (r->strand == 1) revopp(b2->s);
  sink->fn(sink->data, r, b2->s);
}

static void add_to_freq(void *data, const seq_region_t *r, const char *seq) {
  (void)r;
  nucfreq_add((nucfreq_t *)data, seq);
}

static void nucfreq_init(nucfreq_t *nf, int length) {
  memset(nf, 0, sizeof(*nf));
  nf->length = length;
  nf->freq = xcalloc(length, sizeof(*nf->freq));
  nf->difreq = xcalloc(length, sizeof(*nf->difreq));
  nf->totals = xcalloc(length, sizeof(double));
  nf->ditotals = xcalloc(length, sizeof(double));
}

static void nucfreq_free(nucfreq_t *nf) {
  free(nf->freq);
  free(nf->difreq);
  free(nf->totals);
  free(nf->ditotals);
}

static void *nucfreq_fork(void *data) {
  nucfreq_t *part = xmalloc(sizeof(nucfreq_t));
  nucfreq_init(part, ((nucfreq_t *)data)->length);
  return part;
}

// Every entry is a count of whole bases, exact in a double, so the sum does
// not depend on the order in which chromosomes are joined.
static void nucfreq_join(void *data, void *p) {
  nucfreq_t *nf = data, *part = p;
  for (int i = 0; i < nf->length; i++) {
    for (int j = 0; j < 4; j++) nf->freq[i][j] += part->freq[i][j];
    for (int j = 0; j < 16; j++) nf->difreq[i][j] += part->difreq[i][j];
    nf->totals[i] += part->totals[i];
    nf->ditotals[i] += part->ditotals[i];
  }
  nf->nseq += part->nseq;
  nucfreq_free(part);
  free(part);
}

// HOMER pads a region starting before the chromosome with N but still copies
// the full length after it (sindex is zeroed before it is added to slen), so
// such sequences come out too long, which is reproduced here.
static void extract_one(sbuf_t *b1, long cur_start, sbuf_t *b2,
    const seq_region_t *r, long slen, long len_cur_seq) {
  long sindex = (r->start - 1) - cur_start;
  long pos = 0;
  b2->len = 0;
  sbuf_reserve(b2, 16);
  b2->s[0] = '\0';
  if (sindex < 0) {
    long limit = sindex * -1;
    sbuf_reserve(b2, limit + 1);
    for (; pos < limit; pos++) b2->s[pos] = 'N';
    b2->s[pos] = '\0';
    sindex = 0;
    slen += sindex;
  }
  long len2extract = slen;
  if (len_cur_seq < sindex + slen) len2extract = len_cur_seq - (sindex + slen);
  if (len2extract > 0) sbuf_reserve(b2, pos + len2extract + 1);
  for (long j = sindex; j < len2extract + sindex; j++) b2->s[pos++] = b1->s[j];
  b2->s[pos] = '\0';
  if (len_cur_seq < sindex + slen) {
    long extra = sindex + slen - len_cur_seq;
    sbuf_reserve(b2, pos + extra + 1);
    for (long j = 0; j < extra; j++) b2->s[pos++] = 'N';
    b2->s[pos] = '\0';
  }
  b2->len = pos;
}

static void header_name(char *buffer, char *dest) {
  int count = 1;
  while (buffer[count] != '\0') {
    if (buffer[count] < 33) {
      buffer[count] = '\0';
      break;
    }
    count++;
  }
  strcpy(dest, buffer + 1);
}

static void chr_extract(FILE *fpin, seq_region_t **peaks, int n, sink_t *nf,
    sbuf_t *b1, sbuf_t *b2, char *buffer, char *cur_chr) {
  if (n < 1) return;
  const char *chr = peaks[0]->chr;
  char *finished = xcalloc(n, 1);
  int index = 0, done = 0;
  long total_len = 0, cur_start = 0;
  b1->len = 0;
  sbuf_reserve(b1, 16);
  b1->s[0] = '\0';
  long first_start = peaks[0]->start - 1;

  off_t last_pos = ftello(fpin);
  while (fgets(buffer, EXTRACT_BUFFER, fpin) != NULL) {
    // HOMER tests for '\r' at the old length, so CRLF files keep it as an N.
    size_t line_len = strlen(buffer);
    if (line_len > 0 && buffer[line_len - 1] == '\n') buffer[line_len - 1] = '\0';
    if (line_len > 0 && buffer[line_len - 1] == '\r') buffer[line_len - 1] = '\0';
    if (buffer[0] == '>') {
      header_name(buffer, cur_chr);
      if (strcmp(cur_chr, chr) != 0) {
        fseeko(fpin, last_pos, SEEK_SET);
        break;
      }
      index = 0;
      done = 0;
      total_len = 0;
      b1->s[0] = '\0';
      b1->len = 0;
      cur_start = 0;
      first_start = peaks[index]->start - 1;
      last_pos = ftello(fpin);
      continue;
    }
    last_pos = ftello(fpin);

    long L = (long)strlen(buffer);
    total_len += L;
    for (int i = index + 1; i < n; i++) {
      if ((peaks[i]->start - 1) < total_len) {
        index = i;
      } else {
        break;
      }
    }
    if (total_len < first_start) {
      b1->s[0] = '\0';
      b1->len = 0;
      cur_start = 0;
      continue;
    }
    if (b1->s[0] == '\0') cur_start = total_len - L;
    sbuf_reserve(b1, b1->len + L + 1);
    memcpy(b1->s + b1->len, buffer, L);
    b1->len += L;
    b1->s[b1->len] = '\0';

    for (int i = done; i <= index; i++) {
      if (finished[i]) continue;
      if (peaks[i]->end < total_len) {
        long slen = peaks[i]->end - (peaks[i]->start - 1);
        extract_one(b1, cur_start, b2, peaks[i], slen, b1->len);
        emit(nf, b2, peaks[i]);
        finished[i] = 1;
      }
    }
    int chr_done = 0;
    for (int i = done; i < n; i++) {
      if (finished[i] == 0) {
        done = i;
        first_start = peaks[i]->start - 1;
        break;
      }
      if (i == n - 1) chr_done = 1;
    }
    if (chr_done) break;
    if (b1->len > MAX_SEQ_EXTRACT_BUFFER - 2 * EXTRACT_BUFFER) {
      long j = 0;
      for (long i = first_start - cur_start; i < b1->len; i++) b1->s[j++] = b1->s[i];
      b1->s[j] = '\0';
      b1->len = j;
      cur_start = first_start;
    }
  }

  // Regions running to or past the end of the chromosome
  for (int i = done; i < n; i++) {
    if (finished[i]) continue;
    if (peaks[i]->start - 1 >= total_len) break;
    long slen = total_len - (peaks[i]->start - 1);
    extract_one(b1, cur_start, b2, peaks[i], slen, (long)strlen(b1->s));
    emit(nf, b2, peaks[i]);
    finished[i] = 1;
  }
  free(finished);
}

// cmpPeaks with tagStart/tagEnd equal to start/end. Ties have identical
// sequences, so their order does not matter.
static int cmp_region(const void *a, const void *b) {
  const seq_region_t *x = *(seq_region_t *const *)a;
  const seq_region_t *y = *(seq_region_t *const *)b;
  int c = strcmp(x->chr, y->chr);
  if (c) return c;
  if (x->start != y->start) return x->start < y->start ? -1 : 1;
  if (x->end != y->end) return x->end < y->end ? -1 : 1;
  if (x->strand != y->strand) return x->strand < y->strand ? -1 : 1;
  if (fixed(FIX_TIES) && x->id != y->id) return x->id < y->id ? -1 : 1;
  return 0;
}

// PeakLibrary::extractSequence for one FASTA file, in file order (a
// chromosome that reappears is extracted again).
static int extract_all(const char *fasta, seq_region_t *regions, int n,
    sink_t *nf) {
  FILE *fp = fopen(fasta, "r");
  if (fp == NULL) {
    warn("Could not open sequence file: %s", fasta);
    return -1;
  }
  seq_region_t **arr = xmalloc(sizeof(seq_region_t *) * (n ? n : 1));
  for (int i = 0; i < n; i++) arr[i] = &regions[i];
  if (n > 1) qsort(arr, n, sizeof(seq_region_t *), cmp_region);
  char *buffer = xmalloc(EXTRACT_BUFFER);
  char *cur = xmalloc(EXTRACT_BUFFER);
  char *last = xmalloc(EXTRACT_BUFFER);
  char *inner = xmalloc(EXTRACT_BUFFER);
  last[0] = '\0';
  sbuf_t b1 = {0}, b2 = {0};
  off_t last_pos = ftello(fp);
  while (fgets(buffer, EXTRACT_BUFFER, fp) != NULL) {
    if (buffer[0] == '>') {
      header_name(buffer, cur);
      if (strcmp(cur, last) != 0) {
        int lo = 0, hi = n;
        while (lo < hi) {
          int mid = (lo + hi) / 2;
          if (strcmp(arr[mid]->chr, cur) < 0) lo = mid + 1; else hi = mid;
        }
        int k = lo;
        while (k < n && strcmp(arr[k]->chr, cur) == 0) k++;
        if (k > lo) {
          fseeko(fp, last_pos, SEEK_SET);
          chr_extract(fp, arr + lo, k - lo, nf, &b1, &b2, buffer, inner);
        }
        strcpy(last, cur);
      }
    }
    last_pos = ftello(fp);
  }
  fclose(fp);
  free(b1.s);
  free(b2.s);
  free(buffer);
  free(cur);
  free(last);
  free(inner);
  free(arr);
  return 0;
}

// Output ---------------------------------------------------------------------

// homerTools freq prints "%lf" (or "0.0" when empty), which annotatePeaks.pl
// reads back and prints as "%.15g"; going through the text keeps the digits.
static void print_value(FILE *out, double v, int empty) {
  char tmp[64];
  if (empty && fixed(FIX_REPORT)) {
    fprintf(out, "\tNA");
    return;
  }
  if (empty) {
    snprintf(tmp, sizeof(tmp), "0.0");
  } else {
    snprintf(tmp, sizeof(tmp), "%lf", v);
  }
  fprintf(out, "\t%.15g", strtod(tmp, NULL));
}

// Regions on one chromosome held in memory
static void emit_regions(sink_t *sink, const char *chr, long chrlen,
    seq_region_t *const *regs, int n, sbuf_t *seq) {
  for (int k = 0; k < n; k++) {
    const seq_region_t *r = regs[k];
    long len = (long)r->end - r->start + 1;
    if (len < 0) len = 0;
    sbuf_reserve(seq, len + 1);
    for (long j = 0; j < len; j++) {
      long pos = r->start + j;
      seq->s[j] = pos >= 1 && pos <= chrlen ? chr[pos - 1] : 'N';
    }
    seq->s[len] = '\0';
    seq->len = len;
    emit(sink, seq, r);
  }
}

typedef struct {
  sink_t *sink;
  pthread_mutex_t *lock;
  char *chr;            // owned by the task
  long len;
  seq_region_t *const *regs;
  int n;
} chr_task_t;

static void chr_task(void *arg) {
  chr_task_t *t = arg;
  sink_t part = {t->sink->fn, t->sink->fork(t->sink->data), NULL, NULL};
  sbuf_t seq = {0};
  emit_regions(&part, t->chr, t->len, t->regs, t->n, &seq);
  pthread_mutex_lock(t->lock);
  t->sink->join(t->sink->data, part.data);
  pthread_mutex_unlock(t->lock);
  free(seq.s);
  free(t->chr);
  free(t);
}

// The default extractor: each chromosome is read whole (ignoring line
// breaks, carriage returns and other white space), and a region takes the
// bases it covers, with N for positions outside the chromosome. It replaces
// homerTools extract, which pads a region starting before the chromosome
// and then copies too many bases, and keeps CR characters as N. With
// threads and a sink that can fork, the main thread reads the file and each
// chromosome is handed to a thread, at most csr_threads at a time.
static int extract_clean(const char *fasta, seq_region_t *regions, int n,
    sink_t *sink) {
  FILE *fp = fopen(fasta, "r");
  if (fp == NULL) {
    warn("Could not open sequence file: %s", fasta);
    return -1;
  }
  seq_region_t **arr = xmalloc(sizeof(seq_region_t *) * (n ? n : 1));
  for (int i = 0; i < n; i++) arr[i] = &regions[i];
  if (n > 1) qsort(arr, n, sizeof(seq_region_t *), cmp_region);
  char *done = xcalloc(n ? n : 1, 1);
  int parallel = csr_threads > 1 && sink->fork != NULL;
  pool_t *pool = parallel ? pool_start() : NULL;
  pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
  sbuf_t chr = {0}, seq = {0};
  char *name = NULL;
  char *line = NULL;
  size_t cap = 0;
  ssize_t got;
  int more = 1;
  while (more) {
    got = getline(&line, &cap, fp);
    if (got == -1 || line[0] == '>') {
      if (name != NULL) {
        // Regions on this chromosome, once (a repeated name is ignored).
        int lo = 0, hi = n;
        while (lo < hi) {
          int mid = (lo + hi) / 2;
          if (strcmp(arr[mid]->chr, name) < 0) lo = mid + 1; else hi = mid;
        }
        int k = lo;
        while (k < n && strcmp(arr[k]->chr, name) == 0) k++;
        if (k > lo && !done[lo]) {
          memset(done + lo, 1, k - lo);
          if (parallel) {
            chr_task_t *t = xmalloc(sizeof(chr_task_t));
            *t = (chr_task_t){sink, &lock, chr.s, chr.len, arr + lo, k - lo};
            memset(&chr, 0, sizeof(chr));
            pool_submit(pool, chr_task, t);
          } else {
            emit_regions(sink, chr.s, chr.len, arr + lo, k - lo, &seq);
          }
        }
        free(name);
        name = NULL;
      }
      if (got == -1) {
        more = 0;
        continue;
      }
      char *h = line + 1;
      size_t l = 0;
      while (h[l] && (unsigned char)h[l] > 32) l++;
      name = strndup(h, l);
      chr.len = 0;
      continue;
    }
    sbuf_reserve(&chr, chr.len + got + 1);
    for (ssize_t j = 0; j < got; j++) {
      if ((unsigned char)line[j] > 32) chr.s[chr.len++] = line[j];
    }
  }
  if (pool != NULL) pool_finish(pool);
  pthread_mutex_destroy(&lock);
  free(line);
  fclose(fp);
  free(chr.s);
  free(seq.s);
  free(done);
  free(arr);
  return 0;
}

int seqfreq_histogram(FILE *out, const char *fasta, seq_region_t *regions,
    int n, int offset, int maxlen, const char *cmd) {
  nucfreq_t nf;
  nucfreq_init(&nf, maxlen);
  sink_t sink = {add_to_freq, &nf, nucfreq_fork, nucfreq_join};
  int rc = fixed(FIX_SEQUENCE) ? extract_clean(fasta, regions, n, &sink)
                                : extract_all(fasta, regions, n, &sink);

  static const char *names[] = {"A", "C", "G", "T", "A/T", "C/G", "A/G", "C/T",
    "AA", "AC", "AG", "AT", "CA", "CC", "CG", "CT", "GA", "GC", "GG", "GT",
    "TA", "TC", "TG", "TT"};
  // With no sequence homerTools freq crashes before writing anything, so
  // annotatePeaks.pl prints positions only.
  int have = rc == 0 && (nf.nseq > 0 || fixed(FIX_REPORT));
  fprintf(out, "Distance from Center (cmd=%s)", cmd);
  if (have) {
    for (int j = 0; j < 24; j++) fprintf(out, "\t%s frequency", names[j]);
  }
  fprintf(out, "\n");
  int half = -offset;
  for (int p = -half; p <= half; p++) {
    fprintf(out, "%d", p);
    int i = p - offset;
    if (have) {
      if (i >= 0 && i < maxlen) {
        int e = nf.totals[i] < 0.001;
        for (int j = 0; j < 4; j++) {
          print_value(out, e ? 0 : nf.freq[i][j] / nf.totals[i], e);
        }
        double *d = nf.difreq[i];
        double t = nf.ditotals[i];
        int de = t < 0.001;
        print_value(out, de ? 0 : (d[0] + d[3] + d[12] + d[15]) / t, de);
        print_value(out, de ? 0 : (d[5] + d[6] + d[9] + d[10]) / t, de);
        print_value(out, de ? 0 : (d[0] + d[2] + d[8] + d[10]) / t, de);
        print_value(out, de ? 0 : (d[5] + d[7] + d[13] + d[15]) / t, de);
        for (int j = 0; j < 16; j++) print_value(out, de ? 0 : d[j] / t, de);
      } else {
        for (int j = 0; j < 24; j++) fprintf(out, fixed(FIX_REPORT) ? "\tNA" : "\t0");
      }
    }
    fprintf(out, "\n");
  }
  nucfreq_free(&nf);
  return rc;
}

int seqfreq_extract(const char *fasta, seq_region_t *regions, int n,
    void (*fn)(void *data, const seq_region_t *r, const char *seq), void *data) {
  sink_t sink = {fn, data, NULL, NULL};
  if (fixed(FIX_SEQUENCE)) return extract_clean(fasta, regions, n, &sink);
  return extract_all(fasta, regions, n, &sink);
}

// Each region writes its own slot, so the threads need no accumulator.
static void store_seq(void *data, const seq_region_t *r, const char *seq) {
  char **out = data;
  free(out[r->id]);
  out[r->id] = strdup(seq);
}

static void *same_data(void *data) {
  return data;
}

static void no_join(void *data, void *part) {
  (void)data;
  (void)part;
}

int seqfreq_extract_plain(const char *fasta, seq_region_t *regions, int n,
    char **out) {
  for (int i = 0; i < n; i++) regions[i].strand = 0;
  sink_t sink = {store_seq, out, same_data, no_join};
  return extract_clean(fasta, regions, n, &sink);
}
