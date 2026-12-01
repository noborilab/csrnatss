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
#include <sys/stat.h>
#include "annot.h"
#include "callcs.h"
#include "compat.h"
#include "homerutil.h"
#include "ofile.h"
#include "perlish.h"
#include "pool.h"
#include "seqfreq.h"
#include "shape.h"
#include "tagdir.h"
#include "tsspeaks.h"
#include "util.h"

// Fixed values in findcsRNATSS.pl
#define SENSE_SIZE_TSS     150   // $senseSizeTSS
#define MIN_CSRNA_RATIO    "7"   // $mincsRNAforRatioCal (only printed here)
#define FREQ_SIZE          2000  // $freqSize
#define NA_THRESH          -1e10 // initial $inputThresh, $rnaThresh, ...

// -filterSpikes: clusters with at least SPIKE_READS reads, SPIKE_FRAC of them
// at one position and a YRFrac below SPIKE_YR
#define SPIKE_READS        10
#define SPIKE_FRAC         0.9
#define SPIKE_YR           0.5

// Options stay strings because the Perl script prints them verbatim; the
// defaults are spelled as Perl prints the script's literals (2.0 as "2").
typedef struct {
  const char *tagdir, *inputdir, *rnadir, *gtf, *prefix, *genome;
  const char *size, *ntag, *L, *mindist;
  const char *pseudo, *deflog2, *antisense, *sense, *rnaregion;
  const char *dist, *stable, *bi, *maxinput, *maxrna, *mindistdiff;
  const char *rnastrand, *shape_min, *shape_pcts, *srna_sizes;
  // Default mode only: findPeaks' local filter, the sensitive tier and the
  // read filters of each tier ([0] core, [1] sensitive)
  const char *lp, *localsize, *sL, *sLP, *sntag, *smindist, *overlap;
  const char *yr[2], *len[2], *spikes[2];
  const char *newopt;   // the first of these options given
  int fisher, include_single, metagene, homer_compat, nofilter, shape, noshape;
  int sensitive;
} call_opts_t;

static void usage_call(FILE *fp) {
  fprintf(fp,
    "Usage: csrnatss call <csRNA tag directory> [options]\n"
    "\n"
    "Identifies TSS clusters like HOMER's findcsRNATSS.pl, with -genome none\n"
    "or a FASTA file and optionally a GTF annotation and RNA-seq. Writes\n"
    "<prefix>.tss.txt, <prefix>.alltss.txt, <prefix>.stats.txt, with -gtf\n"
    "<prefix>.inputDistribution.txt (with -i) and .rnaDistribution.txt (with\n"
    "-rna), and with a FASTA genome <prefix>.tss.txt.freq.tsv.\n"
    "\n"
    "Options (as in findcsRNATSS.pl):\n"
    "  -o, -prefix <prefix>    output prefix (default: out)\n"
    "  -homerCompat            reproduce findcsRNATSS.pl exactly, bugs included\n"
    "  -i <input tag dir>      csRNA input library\n"
    "  -rna <RNA-seq tag dir>  RNA-seq library (read 5' ends on the RNA strand)\n"
    "  -genome <fasta|none>    genome FASTA file, used for the frequency file\n"
    "  -gtf <file>             gene annotation (GTF, gzipped or not; with\n"
    "                          -homerCompat uncompressed, as for HOMER)\n"
    "  -includeSingleExons     use single-exon genes for the thresholds too\n"
    "  -fisherExact            choose thresholds by hypergeometric p-value\n"
    "  -maxInputLog2Fold <#>   cap on the learned input threshold (3e10)\n"
    "  -maxRNALog2Fold <#>     cap on the learned RNA-seq threshold (3e10)\n"
    "  -size <#>               TSS cluster size for findPeaks (default 150)\n"
    "  -ntagThreshold <#>      minimum normalized tags per cluster (default 7)\n"
    "  -L <#>                  local fold enrichment for findPeaks (default 2)\n"
    "  -minDist <#>            minimum distance between clusters (50, or with\n"
    "                          -homerCompat twice -size)\n"
    "  -pseudoCount <#>        pseudo count for log2 ratios (default 1)\n"
    "  -defaultLog2Fold <#>    log2 fold required when none is learned (1)\n"
    "  -antisenseRegion <#,#>  region for antisense signal (default -500,100)\n"
    "  -rnaRegion <#,#>        region for RNA-seq contamination (-150,-10)\n"
    "  -senseRegion <#,#>      region for RNA-seq stability (-100,500)\n"
    "  -biThreshold <#>        antisense signal for bidirectional (default 2)\n"
    "  -stableThreshold <#>    RNA-seq signal for a stable transcript (2)\n"
    "  -dist <#>               distance from a TSS considered distal (500)\n"
    "  -rnaseqStrand <+|-|both> RNA-seq strand counted, relative to the TSS (+)\n"
    "  -noFilterRNA            use RNA-seq for stability only, not as a filter\n"
    "                          (with -homerCompat neither of these two has any\n"
    "                          effect, as in HOMER)\n"
    "  -minDistDiff <#>        warn below this CDF difference (default 0.15)\n"
    "  -cpu <#>                threads, one chromosome each (default 1); the\n"
    "                          output does not depend on it\n"
    "  -z, -gzip               gzip every output file (<prefix>.tss.txt.gz, ...)\n"
    "  -noShape, -shape        skip <prefix>.shape.txt (written by default), or\n"
    "                          write it with -homerCompat (not written there)\n"
    "  -shapeMinScore <#>      shape.txt: entropy ignores lower counts (0.5)\n"
    "  -shapePercentiles <q,...> shape.txt percentiles (1e-99,0.1,0.2,0.5,0.8,0.9,1)\n"
    "  -srnaSizes <list>       shape.txt: small-RNA read lengths (21-24)\n"
    "  -metagene               accepted without -gtf, with no effect as in HOMER\n"
    "\n"
    "Options of the default mode only (not with -homerCompat):\n"
    "  -LP <#>                 Poisson p-value over the local region (1e-4)\n"
    "  -localSize <#>          size of the local region (10000)\n"
    "  -sensitive              also report sensitive TSS clusters, found with\n"
    "                          -L 0; a Tier column says core or sensitive\n"
    "  -sensitiveL, -sensitiveLP, -sensitiveNtagThreshold, -sensitiveMinDist <#>\n"
    "                          settings of the sensitive clustering (otherwise\n"
    "                          those of the core one, with -L 0)\n"
    "  -tierOverlap <core|sensitive|both>\n"
    "                          which to keep of a valid core and a valid\n"
    "                          sensitive cluster that overlap (core)\n"
    "Read filters of core and of sensitive clusters, \"none\" to turn one off\n"
    "(without -sensitive every cluster is core):\n"
    "  -coreMinYRFrac, -sensitiveMinYRFrac <#>\n"
    "                          YRFrac above this (none; 0.5), needs a genome\n"
    "  -coreMinMedianLength, -sensitiveMinMedianLength <#>\n"
    "                          median read length above this (24; 24)\n"
    "  -coreFilterSpikes, -sensitiveFilterSpikes <yes|no>\n"
    "                          remove clusters with at least 10 reads, 90%% of\n"
    "                          them at one position and YRFrac below 0.5, if\n"
    "                          there is a genome (yes; yes)\n"
    "\n"
    "Not supported yet: -metagene with -gtf, HOMER genome names and FASTA\n"
    "directories.\n");
}

// annotatePeaks.pl -d, i.e. getPeakTags ----------------------------------------

typedef struct {
  int start, end;      // getPeakTags window
  char strand;
  int keep;            // region present in annotatePeaks.pl's position file
} window_t;

// getPeakTags sorts each chromosome's regions three times (after reading and
// after each setPeakTagSize call) before ChrPeaks::countPeakTagsLowMemory.
// The repeats matter, because qsort() can move ties in a sorted array.
// Chromosomes are counted in parallel; each writes only its own peaks.
typedef struct {
  const tagdir_t *dir, *cs;
  const tss_result_t *res;
  window_t *const *win;
  int nwin;
  int mode;           // -rnaseqStrand for the RNA-seq directory
  double **out;
  const int *order, *first;
  tss_peak_t *reg;
  tss_peak_t **arr;
  int *idx;
  chrtags_t *ct;      // one per thread
  // Called with each chromosome's peaks (indices) and tags once counted
  void (*hook)(void *ctx, const int *peaks, int m, const chrtags_t *ct);
  void *hook_ctx;
} quant_job_t;

static void quantify_chr(void *arg, int c, int worker) {
  quant_job_t *q = arg;
  int lo = q->first[c], hi = q->first[c + 1];
  if (lo == hi) return;
  int dc = -1;
  for (int k = 0; k < q->dir->nchr; k++) {
    if (strcmp(q->dir->chr[k], q->cs->chr[c]) == 0) {
      dc = k;
      break;
    }
  }
  if (dc < 0) return;
  chrtags_t *ct = &q->ct[worker];
  tagdir_load_chr(q->dir, dc, ct);
  tss_peak_t *reg = q->reg + lo;
  tss_peak_t **arr = q->arr + lo;
  int *idx = q->idx + lo;
  for (int w = 0; w < q->nwin; w++) {
    int m = 0;
    for (int k = lo; k < hi; k++) {
      int i = q->order[k];
      const window_t *x = &q->win[w][i];
      if (!x->keep) continue;
      tss_peak_t *r = &reg[m];
      memset(r, 0, sizeof(*r));
      r->start = x->start;
      r->end = x->end;
      r->tag_start = x->start;
      r->tag_end = x->end;
      r->strand = x->strand;
      arr[m] = r;
      idx[m] = i;
      m++;
    }
    for (int k = 0; k < m; k++) reg[k].pid = idx[k];
    for (int t = 0; t < 3; t++) tss_sort_chr(arr, m);
    tss_count_tags_strand(arr, m, ct, q->mode);
    for (int k = 0; k < m; k++) q->out[w][arr[k]->pid] = arr[k]->cnt;
  }
  if (q->hook) q->hook(q->hook_ctx, q->order + lo, hi - lo, ct);
}

static void quantify_hook(const tagdir_t *dir, const tss_result_t *res,
    const tagdir_t *cs, window_t *const *win, int nwin, int mode,
    double **out, void (*hook)(void *, const int *, int, const chrtags_t *),
    void *hook_ctx) {
  int n = res->npeaks;
  int *order = xmalloc(sizeof(int) * (n ? n : 1));
  int *first = xcalloc(cs->nchr + 1, sizeof(int));
  for (int i = 0; i < n; i++) first[res->peaks[i].chr + 1]++;
  for (int c = 0; c < cs->nchr; c++) first[c + 1] += first[c];
  int *fill = xmalloc(sizeof(int) * (cs->nchr ? cs->nchr : 1));
  for (int c = 0; c < cs->nchr; c++) fill[c] = first[c];
  for (int i = 0; i < n; i++) order[fill[res->peaks[i].chr]++] = i;
  free(fill);

  for (int w = 0; w < nwin; w++) {
    for (int i = 0; i < n; i++) out[w][i] = 0.0;
  }
  int nw = pool_workers(cs->nchr);
  quant_job_t q = {dir, cs, res, win, nwin, mode, out, order, first,
    xcalloc(n ? n : 1, sizeof(tss_peak_t)),
    xmalloc(sizeof(tss_peak_t *) * (n ? n : 1)),
    xmalloc(sizeof(int) * (n ? n : 1)),
    xcalloc(nw, sizeof(chrtags_t)), hook, hook_ctx};
  long *weight = xmalloc(sizeof(long) * (cs->nchr ? cs->nchr : 1));
  for (int c = 0; c < cs->nchr; c++) weight[c] = first[c + 1] - first[c];
  int *corder = pool_order(weight, cs->nchr);
  pool_for(cs->nchr, corder, quantify_chr, &q);
  for (int w = 0; w < nw; w++) chrtags_free(&q.ct[w]);
  free(q.ct);
  free(q.reg);
  free(q.arr);
  free(q.idx);
  free(weight);
  free(corder);
  free(order);
  free(first);
}

static void quantify(const tagdir_t *dir, const tss_result_t *res,
    const tagdir_t *cs, window_t *const *win, int nwin, int mode,
    double **out) {
  quantify_hook(dir, res, cs, win, nwin, mode, out, NULL, NULL);
}

// <prefix>.shape.txt: shape and read features of each cluster from the
// csRNA library, computed in the csRNA counting pass (report only).
typedef struct {
  const shape_opts_t *o;
  shape_region_t *regs;
  shape_row_t *rows;
  int *pcts;
} shape_ctx_t;

static void shape_hook(void *ctx, const int *peaks, int m, const chrtags_t *ct) {
  shape_ctx_t *s = ctx;
  for (int k = 0; k < m; k++) {
    int i = peaks[k];
    shape_regions(s->o, &s->regs[i], 1, ct, &s->rows[i],
        s->pcts + (size_t)i * s->o->npct);
  }
}

// Sensitive tier ---------------------------------------------------------------

typedef struct {
  int chr, strand, start, end;
  int idx;
} ival_t;

static int cmp_ival(const void *a, const void *b) {
  const ival_t *x = a, *y = b;
  if (x->chr != y->chr) return x->chr < y->chr ? -1 : 1;
  if (x->strand != y->strand) return x->strand < y->strand ? -1 : 1;
  return (x->start > y->start) - (x->start < y->start);
}

// For each cluster of res, 1 if it overlaps, on its strand, one of the
// clusters of core listed in which.
static char *tier_overlaps(const tss_result_t *res, const tss_result_t *core,
    const int *which, int m) {
  ival_t *v = xmalloc(sizeof(ival_t) * (m ? m : 1));
  for (int k = 0; k < m; k++) {
    const tss_peak_t *p = &core->peaks[which[k]];
    v[k] = (ival_t){p->chr, p->strand, p->start, p->end};
  }
  qsort(v, m, sizeof(ival_t), cmp_ival);
  // Running maximum of the ends within each chromosome and strand
  int *maxend = xmalloc(sizeof(int) * (m ? m : 1));
  for (int k = 0; k < m; k++) {
    int same = k > 0 && v[k].chr == v[k - 1].chr && v[k].strand == v[k - 1].strand;
    maxend[k] = same && maxend[k - 1] > v[k].end ? maxend[k - 1] : v[k].end;
  }
  char *out = xcalloc(res->npeaks ? res->npeaks : 1, 1);
  for (int i = 0; i < res->npeaks; i++) {
    const tss_peak_t *p = &res->peaks[i];
    ival_t key = {p->chr, p->strand, p->end, 0, 0};
    int lo = 0, hi = m;   // first interval after key
    while (lo < hi) {
      int mid = (lo + hi) / 2;
      if (cmp_ival(&v[mid], &key) <= 0) lo = mid + 1;
      else hi = mid;
    }
    int k = lo - 1;
    out[i] = k >= 0 && v[k].chr == p->chr && v[k].strand == p->strand &&
        maxend[k] >= p->start;
  }
  free(v);
  free(maxend);
  return out;
}

static int cmp_ival_full(const void *a, const void *b) {
  int c = cmp_ival(a, b);
  if (c) return c;
  const ival_t *x = a, *y = b;
  return (x->end > y->end) - (x->end < y->end);
}

// Appends the sensitive clusters to the core ones, leaving out those with the
// same coordinates as a core cluster (counted in *nsame); returns the tier of
// each cluster (1 = sensitive). Such a shared cluster is core, or with
// prefer_sensitive (-tierOverlap sensitive) sensitive, and judged accordingly.
static char *add_tier(tss_result_t *res, const tss_result_t *sres, int *nsame,
    int prefer_sensitive) {
  int nc = res->npeaks;
  ival_t *v = xmalloc(sizeof(ival_t) * (nc ? nc : 1));
  for (int i = 0; i < nc; i++) {
    const tss_peak_t *p = &res->peaks[i];
    v[i] = (ival_t){p->chr, p->strand, p->start, p->end, i};
  }
  qsort(v, nc, sizeof(ival_t), cmp_ival_full);
  res->peaks = xrealloc(res->peaks, sizeof(tss_peak_t) * (nc + sres->npeaks + 1));
  res->cap = nc + sres->npeaks + 1;
  *nsame = 0;
  char *shared = xcalloc(nc ? nc : 1, 1);
  for (int i = 0; i < sres->npeaks; i++) {
    const tss_peak_t *p = &sres->peaks[i];
    ival_t key = {p->chr, p->strand, p->start, p->end, 0};
    const ival_t *hit = bsearch(&key, v, nc, sizeof(ival_t), cmp_ival_full);
    if (hit != NULL) {
      (*nsame)++;
      shared[hit->idx] = 1;
      continue;
    }
    res->peaks[res->npeaks++] = *p;
  }
  free(v);
  char *tier = xcalloc(res->npeaks ? res->npeaks : 1, 1);
  for (int i = 0; i < nc; i++) tier[i] = prefer_sensitive && shared[i];
  for (int i = nc; i < res->npeaks; i++) tier[i] = 1;
  free(shared);
  return tier;
}

// A filter value: a number, all of it, or quit.
static double filter_num(const char *opt, const char *v) {
  char *end;
  double x = strtod(v, &end);
  if (end == v || *end != '\0' || !isfinite(x)) {
    quit("%s must be a number or none, not \"%s\"", opt, v);
  }
  return x;
}

// Main -----------------------------------------------------------------------

typedef struct {
  char cs[48], in[48], rna[48]; // csRNA, csRNAinput, RNAseq
  char rcs[48], rin[48], rrna[48];  // rev-csRNA, rev-csRNAinput, rev-RNA
  char stable[48];              // stableRNA
  char fold[40], revfold[40], rfold[40], sfold[40];
  double foldv, rfoldv;         // unrounded, as Perl compares them
  double csv, rcsv;             // normalized counts as used in comparisons
  double stablev, rrnav;
  int has_rev;
  int good;
  char status[64];
  int bi, is_stable;
  char re[4];
  int distal;
} row_t;

// Output files, gzipped with -z. *path is the uncompressed name, which is
// also what the frequency file's header names.
static int out_gz;
static ofile_t *outs[8];
static FILE *out_fps[8];

static FILE *open_out(const char *prefix, const char *suffix, char **path) {
  size_t len = strlen(prefix) + strlen(suffix) + 1;
  *path = xmalloc(len);
  snprintf(*path, len, "%s%s", prefix, suffix);
  char *name = ofile_name(*path, out_gz);
  ofile_t *h = ofile_open(name, out_gz);
  free(name);
  for (int k = 0; k < 8; k++) {
    if (outs[k] == NULL) {
      outs[k] = h;
      out_fps[k] = ofile_fp(h);
      return out_fps[k];
    }
  }
  quit("Too many open outputs");
}

// With content non-NULL and -z, *content gets the uncompressed text.
static void close_out_content(FILE *fp, char **content, size_t *len) {
  for (int k = 0; k < 8; k++) {
    if (outs[k] != NULL && out_fps[k] == fp) {
      ofile_close(outs[k], content, len);
      outs[k] = NULL;
      return;
    }
  }
}

static void close_out(FILE *fp, const char *path) {
  (void)path;
  close_out_content(fp, NULL, NULL);
}

// Stands in for HOMER's temporary file "random number", derived from the
// command line so that repeated runs give identical files. "-cpu <n>" is
// left out, and so are -z and -gzip, so that the thread count and the
// compression change nothing but the "cmd =" line.
static double run_number(const char *cmd) {
  unsigned long long h = 1469598103934665603ULL;
  int first = 1, skip = 0;
  const char *c = cmd;
  while (*c) {
    const char *e = strchr(c, ' ');
    size_t len = e ? (size_t)(e - c) : strlen(c);
    if (skip) {
      skip = 0;
    } else if (len == 4 && strncmp(c, "-cpu", 4) == 0) {
      skip = 1;
    } else if ((len == 2 && strncmp(c, "-z", 2) == 0) ||
        (len == 5 && strncmp(c, "-gzip", 5) == 0)) {
    } else {
      if (!first) {
        h ^= (unsigned char)' ';
        h *= 1099511628211ULL;
      }
      for (size_t k = 0; k < len; k++) {
        h ^= (unsigned char)c[k];
        h *= 1099511628211ULL;
      }
      first = 0;
    }
    c += len;
    if (*c == ' ') c++;
  }
  return (double)(h >> 11) / 9007199254740992.0;
}

// A percentage of the valid clusters, or NA when there are none.
static const char *percent(char *buf, int v, int n) {
  if (n == 0) {
    snprintf(buf, 32, "NA");
  } else {
    snprintf(buf, 32, "%.2lf%%", (double)v / n * 100);
  }
  return buf;
}

int cmd_call(int argc, char **argv, const char *cmd) {
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
    usage_call(argc < 2 ? stderr : stdout);
    return argc < 2 ? EXIT_FAILURE : EXIT_SUCCESS;
  }
  call_opts_t o;
  memset(&o, 0, sizeof(o));
  o.tagdir = argv[1];
  o.prefix = "out";
  o.genome = "none";
  o.size = "150";
  o.ntag = "7";
  o.L = "2";
  o.pseudo = "1";
  o.deflog2 = "1";
  o.antisense = "-500,100";
  o.sense = "-100,500";
  o.rnaregion = "-150,-10";
  o.dist = "500";
  o.stable = "2";
  o.bi = "2";
  o.maxinput = "30000000000";   // 3e10 as Perl prints it
  o.maxrna = "30000000000";
  o.mindistdiff = "0.15";
  o.rnastrand = "+";
  o.shape_min = "0.5";
  o.shape_pcts = "1e-99,0.1,0.2,0.5,0.8,0.9,1";
  o.srna_sizes = "21-24";

  // As in findcsRNATSS.pl, a value is the next argument whatever it is.
  for (int i = 2; i < argc; i++) {
    const char *a = argv[i];
    const char **dst = NULL;
    if (strcmp(a, "-i") == 0) dst = &o.inputdir;
    else if (strcmp(a, "-rna") == 0) dst = &o.rnadir;
    else if (strcmp(a, "-o") == 0 || strcmp(a, "-prefix") == 0) dst = &o.prefix;
    else if (strcmp(a, "-gtf") == 0) dst = &o.gtf;
    else if (strcmp(a, "-genome") == 0) dst = &o.genome;
    else if (strcmp(a, "-defaultLog2Fold") == 0) dst = &o.deflog2;
    else if (strcmp(a, "-ntagThreshold") == 0) dst = &o.ntag;
    else if (strcmp(a, "-L") == 0) dst = &o.L;
    else if (strcmp(a, "-size") == 0) dst = &o.size;
    else if (strcmp(a, "-minDist") == 0) dst = &o.mindist;
    else if (strcmp(a, "-senseRegion") == 0) dst = &o.sense;
    else if (strcmp(a, "-antisenseRegion") == 0) dst = &o.antisense;
    else if (strcmp(a, "-rnaRegion") == 0) dst = &o.rnaregion;
    else if (strcmp(a, "-pseudoCount") == 0) dst = &o.pseudo;
    else if (strcmp(a, "-biThreshold") == 0) dst = &o.bi;
    else if (strcmp(a, "-dist") == 0) dst = &o.dist;
    else if (strcmp(a, "-stableThreshold") == 0) dst = &o.stable;
    else if (strcmp(a, "-maxInputLog2Fold") == 0) dst = &o.maxinput;
    else if (strcmp(a, "-maxRNALog2Fold") == 0) dst = &o.maxrna;
    else if (strcmp(a, "-minDistDiff") == 0) dst = &o.mindistdiff;
    else if (strcmp(a, "-rnaseqStrand") == 0) dst = &o.rnastrand;
    else if (strcmp(a, "-shapeMinScore") == 0) dst = &o.shape_min;
    else if (strcmp(a, "-shapePercentiles") == 0) dst = &o.shape_pcts;
    else if (strcmp(a, "-srnaSizes") == 0) dst = &o.srna_sizes;
    else if (strcmp(a, "-LP") == 0) dst = &o.lp;
    else if (strcmp(a, "-localSize") == 0) dst = &o.localsize;
    else if (strcmp(a, "-sensitiveL") == 0) dst = &o.sL;
    else if (strcmp(a, "-sensitiveLP") == 0) dst = &o.sLP;
    else if (strcmp(a, "-sensitiveNtagThreshold") == 0) dst = &o.sntag;
    else if (strcmp(a, "-sensitiveMinDist") == 0) dst = &o.smindist;
    else if (strcmp(a, "-tierOverlap") == 0) dst = &o.overlap;
    else if (strcmp(a, "-coreMinYRFrac") == 0) dst = &o.yr[0];
    else if (strcmp(a, "-sensitiveMinYRFrac") == 0) dst = &o.yr[1];
    else if (strcmp(a, "-coreMinMedianLength") == 0) dst = &o.len[0];
    else if (strcmp(a, "-sensitiveMinMedianLength") == 0) dst = &o.len[1];
    else if (strcmp(a, "-coreFilterSpikes") == 0) dst = &o.spikes[0];
    else if (strcmp(a, "-sensitiveFilterSpikes") == 0) dst = &o.spikes[1];
    const char **newdst[] = {&o.lp, &o.localsize, &o.sL, &o.sLP, &o.sntag, &o.smindist,
      &o.overlap, &o.yr[0], &o.yr[1], &o.len[0], &o.len[1], &o.spikes[0], &o.spikes[1]};
    for (size_t k = 0; dst != NULL && k < sizeof(newdst) / sizeof(newdst[0]); k++) {
      if (dst == newdst[k] && o.newopt == NULL) o.newopt = a;
    }
    if (dst != NULL) {
      if (i + 1 >= argc) quit("Missing value for %s", a);
      *dst = argv[++i];
      continue;
    }
    if (strcmp(a, "-cpu") == 0) {
      if (i + 1 >= argc) quit("Missing value for %s", a);
      pool_set_threads(argv[++i]);
    } else if (strcmp(a, "-fisherExact") == 0) {
      o.fisher = 1;
    } else if (strcmp(a, "-includeSingleExons") == 0) {
      o.include_single = 1;
    } else if (strcmp(a, "-metagene") == 0) {
      o.metagene = 1;
    } else if (strcmp(a, "-noFilterRNA") == 0) {
      o.nofilter = 1;
    } else if (strcmp(a, "-z") == 0 || strcmp(a, "-gzip") == 0) {
      out_gz = 1;
    } else if (strcmp(a, "-shape") == 0) {
      o.shape = 1;
    } else if (strcmp(a, "-noShape") == 0) {
      o.noshape = 1;
    } else if (strcmp(a, "-homerCompat") == 0) {
      o.homer_compat = 1;
    } else if (strcmp(a, "-sensitive") == 0) {
      o.sensitive = 1;
      if (o.newopt == NULL) o.newopt = a;
    } else if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
      usage_call(stdout);
      return EXIT_SUCCESS;
    } else {
      quit("Could not recognize option: \"%s\" (see csrnatss call -h)", a);
    }
  }

  compat_set(o.homer_compat);
  if (o.homer_compat && o.newopt != NULL) {
    quit("%s is not available with -homerCompat", o.newopt);
  }
  if (!o.sensitive && (o.sL || o.sLP || o.sntag || o.smindist || o.overlap ||
      o.yr[1] || o.len[1] || o.spikes[1])) {
    quit("The -sensitive... options and -tierOverlap need -sensitive");
  }
  // Defaults of the default mode: clusters at least 50 bp apart, and the
  // read filters
  if (!o.homer_compat) {
    if (o.mindist == NULL) o.mindist = "50";
    if (o.len[0] == NULL) o.len[0] = "24";
    if (o.spikes[0] == NULL) o.spikes[0] = "yes";
    if (o.sensitive) {
      if (o.yr[1] == NULL) o.yr[1] = "0.5";
      if (o.len[1] == NULL) o.len[1] = "24";
      if (o.spikes[1] == NULL) o.spikes[1] = "yes";
      if (o.sL == NULL) o.sL = "0";
    }
  }
  int ntiers = o.sensitive ? 2 : 1;
  int has_yr[2] = {0, 0}, has_len[2] = {0, 0}, has_spikes[2] = {0, 0};
  double min_yr[2] = {0, 0}, min_len[2] = {0, 0};
  for (int t = 0; t < ntiers; t++) {
    has_yr[t] = o.yr[t] != NULL && strcmp(o.yr[t], "none") != 0;
    has_len[t] = o.len[t] != NULL && strcmp(o.len[t], "none") != 0;
    if (has_yr[t]) min_yr[t] = filter_num(t ? "-sensitiveMinYRFrac" : "-coreMinYRFrac", o.yr[t]);
    if (has_len[t]) {
      min_len[t] = filter_num(t ? "-sensitiveMinMedianLength" : "-coreMinMedianLength", o.len[t]);
    }
    if (o.spikes[t] != NULL) {
      if (strcmp(o.spikes[t], "yes") == 0) has_spikes[t] = 1;
      else if (strcmp(o.spikes[t], "no") != 0) quit("-%sFilterSpikes must be yes or no",
          t ? "sensitive" : "core");
    }
  }
  int filters = has_yr[0] || has_yr[1] || has_len[0] || has_len[1] ||
      has_spikes[0] || has_spikes[1];
  int overlap_mode = 0;   // the tier kept where valid clusters overlap; 2 = both
  if (o.overlap != NULL) {
    if (strcmp(o.overlap, "core") == 0) overlap_mode = 0;
    else if (strcmp(o.overlap, "sensitive") == 0) overlap_mode = 1;
    else if (strcmp(o.overlap, "both") == 0) overlap_mode = 2;
    else quit("-tierOverlap must be core, sensitive or both");
  }
  if (o.gtf != NULL) {
    struct stat gst;
    if (stat(o.gtf, &gst) != 0 || !S_ISREG(gst.st_mode)) {
      quit("Could not open GTF file %s", o.gtf);
    }
    if (o.metagene) quit("-metagene is not supported yet");
  }
  const char *fasta = NULL;
  if (strcmp(o.genome, "none") != 0 && o.genome[0] != '\0') {
    struct stat st;
    if (stat(o.genome, &st) != 0 || !S_ISREG(st.st_mode)) {
      quit("-genome must be 'none' or a FASTA file; %s is not a file (HOMER "
          "genome names and FASTA directories are not supported yet)", o.genome);
    }
    size_t gl = strlen(o.genome);
    // annotatePeaks.pl takes a trailing "r" to mean a masked genome.
    if (gl > 0 && o.genome[gl - 1] == 'r') {
      quit("A FASTA path ending in 'r' is misread by annotatePeaks.pl as a "
          "masked genome request; rename %s", o.genome);
    }
    fasta = o.genome;
  }
  for (int t = 0; t < ntiers; t++) {
    if (has_yr[t] && fasta == NULL) {
      quit("-%sMinYRFrac needs the genome sequence (-genome <FASTA>); set it to "
          "none to call without it", t ? "sensitive" : "core");
    }
  }
  int have_input = o.inputdir != NULL && o.inputdir[0] != '\0';
  int have_rna = o.rnadir != NULL && o.rnadir[0] != '\0';
  // findcsRNATSS.pl reads -rnaseqStrand but never uses it, and sets
  // $noFilterRNA to 0 for -noFilterRNA (line 176).
  int rna_mode = TSS_STRAND_SAME;
  int nofilter = o.nofilter && fixed(FIX_RNAOPTS) && have_rna;
  if (fixed(FIX_RNAOPTS)) {
    if (strcmp(o.rnastrand, "-") == 0) rna_mode = TSS_STRAND_OPPOSITE;
    else if (strcmp(o.rnastrand, "both") == 0) rna_mode = TSS_STRAND_BOTH;
    else if (strcmp(o.rnastrand, "+") != 0) quit("-rnaseqStrand must be +, - or both");
  }

  // findPeaks "$tagDir" -style tss -L $localFold -size $tssSize
  // -ntagThreshold $tagThreshold $minDist
  tss_params_t tp;
  tss_params_default(&tp);
  tss_params_set(&tp, "-L", o.L);
  tss_params_set(&tp, "-size", o.size);
  tss_params_set(&tp, "-ntagThreshold", o.ntag);
  if (o.mindist != NULL) tss_params_set(&tp, "-minDist", o.mindist);
  if (o.lp != NULL) tss_params_set(&tp, "-LP", o.lp);
  if (o.localsize != NULL) tss_params_set(&tp, "-localSize", o.localsize);
  if (tp.peak_size < 1) quit("-size must be at least 1");
  // The sensitive tier: the core settings with the -sensitive* ones on top
  tss_params_t sp = tp;
  if (o.sL != NULL) tss_params_set(&sp, "-L", o.sL);
  if (o.sLP != NULL) tss_params_set(&sp, "-LP", o.sLP);
  if (o.sntag != NULL) tss_params_set(&sp, "-ntagThreshold", o.sntag);
  if (o.smindist != NULL) tss_params_set(&sp, "-minDist", o.smindist);
  if (!o.homer_compat) {
    // findPeaks falls back to twice -size for a -minDist below 1, which here would
    // silently replace the default of 50.
    const char *md[2] = {o.mindist, o.smindist};
    for (int k = 0; k < 2; k++) {
      if (md[k] == NULL) continue;
      char *end;
      long v = strtol(md[k], &end, 10);
      if (end == md[k] || *end != '\0' || v < 1) {
        quit("%s must be a whole number of at least 1, not \"%s\"",
            k ? "-sensitiveMinDist" : "-minDist", md[k]);
      }
    }
    // -L 0 turns findPeaks' local filter off, Poisson test included.
    if ((o.lp || o.localsize) && !(tp.local_fold > 0)) {
      quit("%s has no effect with -L 0, which turns the local filter off; a small "
          "positive -L such as 1e-9 keeps only the Poisson test", o.lp ? "-LP" : "-localSize");
    }
    if (o.sLP && !(sp.local_fold > 0)) {
      quit("-sensitiveLP has no effect while the sensitive tier uses -L 0; set "
          "-sensitiveL to a small positive value such as 1e-9 to keep only the Poisson test");
    }
  }

  tagdir_t *td = tagdir_open(o.tagdir);
  tagdir_t *ti = have_input ? tagdir_open(o.inputdir) : NULL;
  tagdir_t *tr = have_rna ? tagdir_open(o.rnadir) : NULL;
  tss_result_t res;
  char *tier = NULL;    // 1 for sensitive clusters
  int nsame = 0;        // sensitive clusters identical to a core one
  int ncore = 0;        // clusters of the core run, which come first
  debug_mark("start");
  if (o.sensitive) fprintf(stderr, "\tCore TSS clusters:\n");
  tss_cluster_run(&res, &tp, td);
  ncore = res.npeaks;
  if (o.sensitive) {
    fprintf(stderr, "\tSensitive TSS clusters:\n");
    tss_result_t sres;
    tss_cluster_run(&sres, &sp, td);
    tier = add_tier(&res, &sres, &nsame, overlap_mode == 1);
    tss_result_free(&sres);
  }
  debug_mark("clusters");
  int n = res.npeaks;

  // annotatePeaks.pl -size 150 counts -75..75 around the adjusted centre;
  // the antisense window (adjustPeakFile.pl -flipStrand) is counted whole.
  // bed2pos.pl drops regions starting before 0.
  adjust_t sense = adjust_spec("150", "-size");
  adjust_t anti = adjust_spec(o.antisense, "-antisenseRegion");
  int half_sense = SENSE_SIZE_TSS / 2;
  // RNA-seq: just upstream (-rnaRegion) and over the transcript
  // (-senseRegion), counted whole like the antisense window.
  adjust_t up = {0}, stab = {0};
  if (have_rna) {
    up = adjust_spec(o.rnaregion, "-rnaRegion");
    stab = adjust_spec(o.sense, "-senseRegion");
  }
  window_t *wsense = xmalloc(sizeof(window_t) * (n ? n : 1));
  window_t *wanti = xmalloc(sizeof(window_t) * (n ? n : 1));
  window_t *wup = xmalloc(sizeof(window_t) * (n ? n : 1));
  window_t *wstab = xmalloc(sizeof(window_t) * (n ? n : 1));
  for (int i = 0; i < n; i++) {
    const tss_peak_t *p = &res.peaks[i];
    int minus = p->strand == 1;
    long s, e;
    adjust_region(&sense, p->start, p->end, minus, &s, &e);
    long ref = (s + e) / 2;
    wsense[i].start = (int)(ref - half_sense);
    wsense[i].end = (int)(ref + half_sense);
    wsense[i].strand = minus ? 1 : 0;
    wsense[i].keep = 1;
    wanti[i].keep = 0;
    if (anti.ok) {
      adjust_region(&anti, p->start, p->end, minus, &s, &e);
      wanti[i].start = (int)s;
      wanti[i].end = (int)e;
      wanti[i].strand = minus ? 0 : 1;
      wanti[i].keep = s >= 0 || fixed(FIX_NEGSTART);
    }
    const adjust_t *rw[2] = {&up, &stab};
    window_t *ww[2] = {wup, wstab};
    for (int k = 0; k < 2; k++) {
      ww[k][i].keep = 0;
      if (!have_rna || !rw[k]->ok) continue;
      adjust_region(rw[k], p->start, p->end, minus, &s, &e);
      ww[k][i].start = (int)s;
      ww[k][i].end = (int)e;
      ww[k][i].strand = minus ? 1 : 0;
      ww[k][i].keep = s >= 0 || fixed(FIX_NEGSTART);
    }
  }

  // Windows: sense, antisense, then for RNA-seq upstream and stable.
  // csRNA is counted in the stable window too (line 948).
  window_t *wins[4] = {wsense, wanti, wup, wstab};
  window_t *cswins[3] = {wsense, wanti, wstab};
  double *cs_counts[3], *in_counts[2], *rna_counts[4];
  for (int w = 0; w < 4; w++) {
    if (w < 3) cs_counts[w] = xmalloc(sizeof(double) * (n ? n : 1));
    if (w < 2) in_counts[w] = xmalloc(sizeof(double) * (n ? n : 1));
    rna_counts[w] = xmalloc(sizeof(double) * (n ? n : 1));
  }
  // shape.txt: written by default, with -homerCompat only on request. The
  // read filters need its features even when it is not written.
  int want_shape = !o.noshape && (o.shape || !o.homer_compat);
  int need_shape = want_shape || filters;
  shape_opts_t so;
  memset(&so, 0, sizeof(so));
  double *spct = NULL;
  char *ssizes = NULL, **sseq = NULL;
  shape_ctx_t sctx = {&so, NULL, NULL, NULL};
  if (need_shape) {
    so.min_score = perl_num(o.shape_min);
    shape_parse_pcts(o.shape_pcts, &spct, &so.npct);
    so.pct = spct;
    ssizes = shape_parse_sizes(o.srna_sizes);
    so.srna = ssizes;
    sctx.regs = xcalloc(n ? n : 1, sizeof(shape_region_t));
    sctx.rows = xcalloc(n ? n : 1, sizeof(shape_row_t));
    sctx.pcts = xcalloc((size_t)(n ? n : 1) * so.npct, sizeof(int));
    for (int i = 0; i < n; i++) {
      sctx.regs[i].start = res.peaks[i].start;
      sctx.regs[i].end = res.peaks[i].end;
      sctx.regs[i].strand = res.peaks[i].strand == 1 ? 1 : 0;
    }
    if (fasta != NULL) {
      // One base either side, for the initiator at the cluster's edges
      seq_region_t *sr = xmalloc(sizeof(seq_region_t) * (n ? n : 1));
      sseq = xcalloc(n ? n : 1, sizeof(char *));
      for (int i = 0; i < n; i++) {
        sr[i].chr = td->chr[res.peaks[i].chr];
        sr[i].start = res.peaks[i].start - 1;
        sr[i].end = res.peaks[i].end + 1;
        sr[i].id = i;
      }
      seqfreq_extract_plain(fasta, sr, n, sseq);
      for (int i = 0; i < n; i++) sctx.regs[i].seq = sseq[i];
      free(sr);
      debug_mark("shape sequences");
    }
  }
  quantify_hook(td, &res, td, cswins, tr ? 3 : 2, TSS_STRAND_SAME, cs_counts,
      need_shape ? shape_hook : NULL, &sctx);
  debug_mark("csRNA counts");
  if (ti) quantify(ti, &res, td, wins, 2, TSS_STRAND_SAME, in_counts);
  debug_mark("input counts");
  if (tr) quantify(tr, &res, td, wins, 4, rna_mode, rna_counts);
  debug_mark("RNA-seq counts");

  char *cs_total = perl_tag_total(o.tagdir);
  char *in_total = ti ? perl_tag_total(o.inputdir) : NULL;
  char *rna_total = tr ? perl_tag_total(o.rnadir) : NULL;
  double cs_tot = perl_num(cs_total);
  double in_tot = in_total ? perl_num(in_total) : 0;
  double rna_tot = rna_total ? perl_num(rna_total) : 0;

  double pc = perl_num(o.pseudo);
  // With zero counts and no pseudo count the log2 ratio is undefined, and
  // findcsRNATSS.pl dies dividing by zero.
  if (fixed(FIX_REPORT) && !(pc > 0)) {
    quit("-pseudoCount must be greater than 0 (got %s)", o.pseudo);
  }
  double bi_thresh = perl_num(o.bi);

  row_t *rows = xcalloc(n ? n : 1, sizeof(row_t));
  int noverinput = 0, noverrna = 0, noverboth = 0, nbi = 0, ndistal = 0;
  int nstable = 0;
  int ncodes[6] = {0};   // SS, SU, S, US, UU, U
  // The folds (findcsRNATSS.pl lines 360 and 363, 911, 948) and the
  // antisense ratio (line 994) can all die before any output exists.
  for (int i = 0; i < n; i++) {
    row_t *r = &rows[i];
    r->csv = normalized_count(r->cs, sizeof(r->cs), cs_counts[0][i], cs_tot);
    if (ti) {
      double inv = normalized_count(r->in, sizeof(r->in), in_counts[0][i], in_tot);
      r->foldv = perl_log2_ratio(r->csv, inv, pc, 360);
      perl_fmt(r->foldv, r->fold, sizeof(r->fold));
    } else {
      snprintf(r->in, sizeof(r->in), "na");
      snprintf(r->fold, sizeof(r->fold), "na");
    }
    // Until the windows below replace them, RNAseq and stableRNA are the
    // RNA-seq count of the 150 bp window, and Log2Ratio vs. stableRNA is
    // empty (lines 357-364).
    r->sfold[0] = '\0';
    if (tr) {
      double rv = normalized_count(r->rna, sizeof(r->rna), rna_counts[0][i], rna_tot);
      r->rfoldv = perl_log2_ratio(r->csv, rv, pc, 363);
      perl_fmt(r->rfoldv, r->rfold, sizeof(r->rfold));
      snprintf(r->stable, sizeof(r->stable), "%s", r->rna);
      r->stablev = rv;
    } else {
      snprintf(r->rna, sizeof(r->rna), "na");
      snprintf(r->rfold, sizeof(r->rfold), "na");
      snprintf(r->stable, sizeof(r->stable), "na");
    }
  }


  // findcsRNATSS.pl lines 378-871
  annot_result_t ann;
  memset(&ann, 0, sizeof(ann));
  if (o.gtf != NULL) {
    annot_opts_t ao;
    memset(&ao, 0, sizeof(ao));
    ao.gtf = o.gtf;
    ao.fasta = fasta;
    ao.cs = td;
    ao.in = ti;
    ao.rna = tr;
    ao.cs_total = cs_total;
    ao.in_total = in_total;
    ao.rna_total = rna_total;
    ao.rnaregion = o.rnaregion;
    ao.rna_mode = rna_mode;
    ao.min_dist_diff = perl_num(o.mindistdiff);
    ao.include_single = o.include_single;
    ao.fisher = o.fisher;
    ao.pc = pc;
    ao.prefix = o.prefix;
    ao.gz = out_gz;
    ao.nthresh = tier ? ncore : 0;
    annot_run(&ao, &res, td, &ann);
    debug_mark("annotation");
  }
  // $inputThresh, printed as Perl prints the number or as the option string
  char thresh_str[64];
  double input_thresh = NA_THRESH;
  perl_fmt(NA_THRESH, thresh_str, sizeof(thresh_str));
  if (ann.have_thresh) {
    input_thresh = ann.thresh;
    perl_fmt(ann.thresh, thresh_str, sizeof(thresh_str));
  }
  if (o.gtf != NULL && input_thresh > perl_num(o.maxinput)) {
    input_thresh = perl_num(o.maxinput);
    snprintf(thresh_str, sizeof(thresh_str), "%s", o.maxinput);
  }
  if (input_thresh < -1e9 && have_input) {
    input_thresh = perl_num(o.deflog2);
    snprintf(thresh_str, sizeof(thresh_str), "%s", o.deflog2);
  }
  // $rnaThresh in the same way (lines 854-872)
  char rthresh_str[64];
  double rna_thresh = NA_THRESH;
  perl_fmt(NA_THRESH, rthresh_str, sizeof(rthresh_str));
  if (ann.have_rthresh) {
    rna_thresh = ann.rthresh;
    perl_fmt(ann.rthresh, rthresh_str, sizeof(rthresh_str));
  }
  if (o.gtf != NULL && rna_thresh > perl_num(o.maxrna)) {
    rna_thresh = perl_num(o.maxrna);
    snprintf(rthresh_str, sizeof(rthresh_str), "%s", o.maxrna);
  }
  if (rna_thresh < -1e9 && have_rna) {
    rna_thresh = perl_num(o.deflog2);
    snprintf(rthresh_str, sizeof(rthresh_str), "%s", o.deflog2);
  }
  double dist_thresh = perl_num(o.dist);
  double stable_thresh = perl_num(o.stable);

  // RNA-seq just upstream, then over the transcript (lines 875-951). A
  // window bed2pos.pl drops leaves the earlier values in place.
  for (int i = 0; tr && i < n; i++) {
    row_t *r = &rows[i];
    if (!wup[i].keep) continue;
    double rv = normalized_count(r->rna, sizeof(r->rna), rna_counts[2][i], rna_tot);
    r->rfoldv = perl_log2_ratio(r->csv, rv, pc, 911);
    perl_fmt(r->rfoldv, r->rfold, sizeof(r->rfold));
  }
  for (int i = 0; tr && i < n; i++) {
    row_t *r = &rows[i];
    if (!wstab[i].keep) continue;
    char tmp[48];
    double cv = normalized_count(tmp, sizeof(tmp), cs_counts[2][i], cs_tot);
    r->stablev = normalized_count(r->stable, sizeof(r->stable), rna_counts[3][i], rna_tot);
    perl_fmt(perl_log2_ratio(r->stablev, cv, pc, 948), r->sfold, sizeof(r->sfold));
  }

  for (int i = 0; i < n; i++) {
    row_t *r = &rows[i];
    if (!wanti[i].keep) continue;
    r->has_rev = 1;
    r->rcsv = normalized_count(r->rcs, sizeof(r->rcs), cs_counts[1][i], cs_tot);
    if (ti) {
      normalized_count(r->rin, sizeof(r->rin), in_counts[1][i], in_tot);
    } else {
      snprintf(r->rin, sizeof(r->rin), "na");
    }
    if (tr) {
      r->rrnav = normalized_count(r->rrna, sizeof(r->rrna), rna_counts[1][i], rna_tot);
    } else {
      snprintf(r->rrna, sizeof(r->rrna), "na");
    }
    perl_fmt(perl_log2_ratio(r->csv, r->rcsv, pc, 994),
        r->revfold, sizeof(r->revfold));
  }
  // Removed by each filter in each tier (of the clusters over input and RNA)
  int nfilt[2][3] = {{0, 0, 0}, {0, 0, 0}};
  int nvalid = 0, npass = 0;
  for (int i = 0; i < n; i++) {
    row_t *r = &rows[i];
    int good = 1;
    snprintf(r->status, sizeof(r->status), "FP");
    // A fold equal to the threshold is not over it.
    if (!ti || r->foldv > input_thresh) {
      noverinput++;
    } else {
      good = 0;
      strcat(r->status, "-overInput");
    }
    // -noFilterRNA: HOMER's own code for it sets the threshold to -1e9.
    if (!tr || nofilter || r->rfoldv > rna_thresh) {
      noverrna++;
    } else {
      good = 0;
      strcat(r->status, "-overRNA");
    }
    if (good) noverboth++;
    if (filters) {
      const shape_row_t *sr = &sctx.rows[i];
      int t = tier ? tier[i] : 0;
      if (has_yr[t] && !isnan(sr->yr_frac) && !(sr->yr_frac > min_yr[t])) {
        nfilt[t][0] += good;
        good = 0;
        strcat(r->status, "-YRFrac");
      }
      if (has_len[t] && !isnan(sr->med_len) && !(sr->med_len > min_len[t])) {
        nfilt[t][1] += good;
        good = 0;
        strcat(r->status, "-readLength");
      }
      if (has_spikes[t] && sr->reads >= SPIKE_READS && sr->top_frac >= SPIKE_FRAC &&
          sr->yr_frac < SPIKE_YR) {
        nfilt[t][2] += good;
        good = 0;
        strcat(r->status, "-spike");
      }
    }
    if (good) {
      npass++;
      snprintf(r->status, sizeof(r->status), "valid");
    }
    r->good = good;
    r->distal = o.gtf == NULL || !ann.rows[i].has_dist ||
        labs(ann.rows[i].dist) > dist_thresh;
    // Without RNA-seq every cluster is unstable (U), and so is the
    // antisense side of a bidirectional one.
    r->is_stable = tr && r->stablev > stable_thresh;
    r->bi = r->has_rev && r->rcsv > bi_thresh;
    snprintf(r->re, sizeof(r->re), "%s%s", r->is_stable ? "S" : "U",
        !r->bi ? "" : tr && r->rrnav > stable_thresh ? "S" : "U");
  }
  // Where a valid core and a valid sensitive cluster overlap, -tierOverlap
  // keeps one of them (or both).
  int ndropped = 0;
  if (tier && overlap_mode != 2) {
    int *w = xmalloc(sizeof(int) * (n ? n : 1));
    int m = 0;
    for (int i = 0; i < n; i++) {
      if (rows[i].good && tier[i] == overlap_mode) w[m++] = i;
    }
    char *ov = tier_overlaps(&res, &res, w, m);
    for (int i = 0; i < n; i++) {
      row_t *r = &rows[i];
      if (!r->good || tier[i] == overlap_mode || !ov[i]) continue;
      r->good = 0;
      snprintf(r->status, sizeof(r->status), "%s",
          overlap_mode == 0 ? "overlapsCore" : "overlapsSensitive");
      ndropped++;
    }
    free(ov);
    free(w);
  }
  int nvalid_tier[2] = {0, 0};
  for (int i = 0; i < n; i++) {
    const row_t *r = &rows[i];
    if (!r->good) continue;
    nvalid++;
    nvalid_tier[tier ? tier[i] : 0]++;
    if (r->distal) ndistal++;
    if (r->bi) nbi++;
    if (r->is_stable) nstable++;
    const char *codes[] = {"SS", "SU", "S", "US", "UU", "U"};
    for (int k = 0; k < 6; k++) {
      if (strcmp(r->re, codes[k]) == 0) ncodes[k]++;
    }
  }

  // <prefix>.tss.txt and <prefix>.alltss.txt
  char *tss_path, *all_path;
  FILE *ftss = open_out(o.prefix, ".tss.txt", &tss_path);
  FILE *fall = open_out(o.prefix, ".alltss.txt", &all_path);
  const char *header =
    "#tssClusterID\tchr\tstart\tend\tstrand\tscore\tfocusRatio\tcsRNA\tcsRNAinput\tRNAseq\tannotation"
    "\tgene associated with annotation\tLog2Ratio vs. Input\tLog2Ratio vs. RNAseq"
    "\tstableRNA\tLog2Ratio vs. stableRNA"
    "\trev-csRNA\trev-csRNAinput\trev-RNA\tBidirectionalRatio"
    "\tClosest TSS Symbol\tClosest TSS distance\tClosest TSS transcript\tClosest TSS gene\tClosest TSS type"
    "\tTSS status\tPromoter Proximal/Distal\tStable/Unstable\tBidirectional\tRegulatory Element Configuration"
    "\tDistance to 1st Splice Donor\t1st Splice Donor Sequence";
  for (int k = 0; k < 2; k++) {
    FILE *fp = k == 0 ? ftss : fall;
    fputs(header, fp);
    fputs(tier ? "\tTier\n" : "\n", fp);
  }
  char vbuf[64];
  for (int i = 0; i < n; i++) {
    const tss_peak_t *p = &res.peaks[i];
    const row_t *r = &rows[i];
    const char *chr = td->chr[p->chr];
    char dir = p->strand == 1 ? '-' : '+';
    tss_format_value(vbuf, sizeof(vbuf), p->v);
    for (int k = 0; k < 2; k++) {
      FILE *fp = k == 0 ? fall : ftss;
      if (k == 1 && !r->good) continue;
      const annot_row_t *a = o.gtf != NULL ? &ann.rows[i] : NULL;
      fprintf(fp, "TSS-%s:%d-%d,%c\t%s\t%d\t%d\t%c\t%s\t%.3f", chr, p->start,
          p->end, dir, chr, p->start, p->end, dir, vbuf, p->focus_ratio);
      fprintf(fp, "\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s", r->cs, r->in,
          r->rna, a ? a->ann : "other", a ? a->anngene : "na", r->fold,
          r->rfold, r->stable, r->sfold);
      if (r->has_rev) {
        fprintf(fp, "\t%s\t%s\t%s\t%s", r->rcs, r->rin, r->rrna, r->revfold);
      } else {
        fprintf(fp, "\tna\tna\tna\tna");
      }
      // Gene before transcript, despite the header
      if (a && a->has_dist) {
        fprintf(fp, "\t%s\t%ld\t%s\t%s\t%s", a->symbol ? a->symbol : "", a->dist,
            a->gene ? a->gene : "", a->trans, a->type ? a->type : "");
      } else {
        fprintf(fp, "\t\tNA\t\tNA\t");
      }
      fprintf(fp, "\t%s\t%s\t%s\t%s\t%s\t%s\t%s", r->status,
          r->distal ? "distal" : "proximal",
          r->is_stable ? "stable" : "unstable",
          r->bi ? "bidirectional" : "unidirectional", r->re,
          a ? a->dist2donor : "", a ? a->donor : "");
      if (tier) fputs(tier[i] ? "\tsensitive" : "\tcore", fp);
      fputc('\n', fp);
    }
  }
  close_out(ftss, tss_path);
  close_out(fall, all_path);

  // <prefix>.shape.txt, in the order of alltss.txt
  if (want_shape) {
    char *shape_path;
    FILE *fsh = open_out(o.prefix, ".shape.txt", &shape_path);
    shape_print_header(fsh, &so, "tssClusterID", 1);
    for (int i = 0; i < n; i++) {
      const tss_peak_t *p = &res.peaks[i];
      const char *chr = td->chr[p->chr];
      char dir = p->strand == 1 ? '-' : '+';
      fprintf(fsh, "TSS-%s:%d-%d,%c", chr, p->start, p->end, dir);
      shape_print_row(fsh, &so, &sctx.rows[i], sctx.pcts + (size_t)i * so.npct);
      fprintf(fsh, "\t%lf\t%lf\n", p->dispersion, p->periodic);
    }
    close_out(fsh, shape_path);
    free(shape_path);
  }
  if (need_shape) {
    for (int i = 0; sseq && i < n; i++) free(sseq[i]);
    free(sseq);
    free(sctx.regs);
    free(sctx.rows);
    free(sctx.pcts);
    free(spct);
    free(ssizes);
  }

  // <prefix>.stats.txt
  char *stats_path;
  FILE *fs = open_out(o.prefix, ".stats.txt", &stats_path);
  fprintf(fs, "cmd = %s\n\n", cmd);
  fprintf(fs, "Total csRNA reads: %s (%s)\n", cs_total, o.tagdir);
  if (ti) fprintf(fs, "Total input reads: %s (%s)\n", in_total, o.inputdir);
  if (tr) fprintf(fs, "Total rna reads: %s (%s)\n", rna_total, o.rnadir);
  int ntss = nvalid;
  fprintf(fs, "\ntotal putative TSS clusters\t%d\n", n);
  fprintf(fs, "Valid TSS clusters\t%d\n", ntss);
  fprintf(fs, "\ttotal over input\t%d\n", noverinput);
  fprintf(fs, "\ttotal over rna  \t%d\n", noverrna);
  fprintf(fs, "\ttotal over both \t%d\n", noverboth);
  if (filters) fprintf(fs, "\ttotal passing read filters\t%d\n", npass);
  if (tier && overlap_mode != 2) {
    fprintf(fs, "\ttotal without overlapping %s clusters\t%d\n",
        overlap_mode == 0 ? "core" : "sensitive", nvalid);
  }
  if (ntss == 0 && !fixed(FIX_REPORT)) {
    // Perl dies dividing by ntss in the next line.
    close_out(fs, stats_path);
    fprintf(stderr, "Illegal division by zero at %s line 1162.\n", SCRIPT);
    return PERL_DIE_PLAIN;
  }
  // Percentages of the valid clusters; NA when there are none.
  char pct[32];
  fprintf(fs, "\nFraction Promoter-Distal TSS clusters: %s\n", percent(pct, ndistal, ntss));
  fprintf(fs, "Fraction of stable transcript TSS clusters: %s\n", percent(pct, nstable, ntss));
  fprintf(fs, "Fraction of bidirectional TSS clusters: %s\n", percent(pct, nbi, ntss));
  fprintf(fs, "Regulatory Element Configurations of each TSS cluster:\n");
  const char *codes[] = {"SS", "SU", "S", "US", "UU", "U"};
  for (int k = 0; k < 6; k++) {
    int v = ncodes[k];
    fprintf(fs, "\t%s: %d (%s)\n", codes[k], v, percent(pct, v, ntss));
  }
  char nb[64];
  fprintf(fs, "\nvs. Input (-i):\n");
  fprintf(fs, "\tlog2 fold vs. input: %s\n", thresh_str);
  fprintf(fs, "\tMaximum CDF difference: %s\n",
      perl_fmt(ann.have_thresh ? ann.maxdiff : NA_THRESH, nb, sizeof(nb)));
  fprintf(fs, "\tTotal TP (tss) regions: %d\n", ann.ntp);
  fprintf(fs, "\tTotal FP (exon) regions: %d\n", ann.nfp);
  fprintf(fs, "\nvs. RNA-seq (-rna):\n");
  fprintf(fs, "\tlog2 fold vs. rna: %s\n", rthresh_str);
  fprintf(fs, "\tMaximum CDF difference: %s\n",
      perl_fmt(ann.have_rthresh ? ann.rmaxdiff : NA_THRESH, nb, sizeof(nb)));
  fprintf(fs, "\tTotal TP (tss) regions: %d\n", ann.ntp_rna);
  fprintf(fs, "\tTotal FP (exon) regions: %d\n", ann.nfp_rna);
  if (nofilter) fprintf(fs, "\tRNA-seq was not used to filter putative TSS clusters\n");
  fprintf(fs, "Normalized tag threshold used for initial TSS cluster calls: %s\n", o.ntag);
  if (tier) {
    fprintf(fs, "\nSensitive TSS clusters:");
    if (o.sL) fprintf(fs, " -L %s", o.sL);
    if (o.sLP) fprintf(fs, " -LP %s", o.sLP);
    if (o.sntag) fprintf(fs, " -ntagThreshold %s", o.sntag);
    if (o.smindist) fprintf(fs, " -minDist %s", o.smindist);
    fprintf(fs, "\n");
    int ntier[2] = {0, 0};
    for (int i = 0; i < n; i++) ntier[(int)tier[i]]++;
    fprintf(fs, "\tcore TSS clusters\t%d (%d valid)\n", ntier[0], nvalid_tier[0]);
    fprintf(fs, "\tsensitive TSS clusters\t%d (%d valid), besides %d identical to core ones\n",
        ntier[1], nvalid_tier[1], nsame);
    fprintf(fs, "\toverlapping valid clusters kept\t%s (%d dropped)\n",
        overlap_mode == 0 ? "core" : overlap_mode == 1 ? "sensitive" : "both", ndropped);
  }
  if (filters) {
    fprintf(fs, "\nRead filters (clusters over input and RNA-seq removed, each counted "
        "under the first filter it failed):\n");
    for (int t = 0; t < ntiers; t++) {
      fprintf(fs, "\t%s:", t ? "sensitive" : "core");
      if (has_yr[t]) fprintf(fs, " YRFrac > %s", o.yr[t]);
      if (has_len[t]) fprintf(fs, "%s medianLength > %s", has_yr[t] ? "," : "", o.len[t]);
      if (has_spikes[t]) fprintf(fs, "%s spikes", has_yr[t] || has_len[t] ? "," : "");
      if (!has_yr[t] && !has_len[t] && !has_spikes[t]) fprintf(fs, " none");
      fprintf(fs, "\n");
      if (has_yr[t]) fprintf(fs, "\t\tYRFrac\t%d\n", nfilt[t][0]);
      if (has_len[t]) fprintf(fs, "\t\tread length\t%d\n", nfilt[t][1]);
      if (has_spikes[t]) fprintf(fs, "\t\tspikes\t%d\n", nfilt[t][2]);
    }
    if (has_spikes[0] || has_spikes[1]) {
      fprintf(fs, "\tspikes: %d reads or more, %g of them at one position and YRFrac < %g%s\n",
          SPIKE_READS, SPIKE_FRAC, SPIKE_YR, fasta ? "" : " (not applied without a genome)");
    }
  }
  fprintf(fs, "\nRead threshold for input/RNA distribution: %s\n", MIN_CSRNA_RATIO);
  fprintf(fs, "Thresholds for enrichment over input and rna determined by%s\n",
      o.fisher ? " fisher exact test" : " max CDF difference");
  fprintf(fs, "PseudoCount for fold change stats: %s\n", o.pseudo);
  fprintf(fs, "Size of TSS region for read counting: %d\n", SENSE_SIZE_TSS);
  fprintf(fs, "Size of region to assess RNAseq contamiation: %s\n", o.rnaregion);
  fprintf(fs, "Size of region to assess RNAseq stability: %s\n", o.sense);
  fprintf(fs, "Size of region to assess antisense levels: %s\n", o.antisense);
  fprintf(fs, "Distance from annotated promoter considered distal: %s\n", o.dist);
  fprintf(fs, "Normalized RNAseq signal to be considered stable: %s\n", o.stable);
  fprintf(fs, "Normalized antisense signal to be considered bidirectional: %s\n", o.bi);
  fprintf(fs, "\nRandom number used: %s\n", perl_fmt(run_number(cmd), nb, sizeof(nb)));
  fprintf(fs, "\n");
  char *stats_text;
  size_t stats_len;
  close_out_content(fs, &stats_text, &stats_len);

  FILE *rf = stats_text ? NULL : fopen(stats_path, "r");
  if (stats_text) {
    fwrite(stats_text, 1, stats_len, stderr);
    free(stats_text);
  } else if (rf != NULL) {
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), rf)) > 0) fwrite(buf, 1, got, stderr);
    fclose(rf);
  }

  // <prefix>.tss.txt.freq.tsv
  if (fasta != NULL) {
    adjust_t fa = adjust_spec("2000", "-size");
    seq_region_t *sr = xmalloc(sizeof(seq_region_t) * (ntss ? ntss : 1));
    int m = 0;
    for (int i = 0; i < n; i++) {
      if (!rows[i].good) continue;
      const tss_peak_t *p = &res.peaks[i];
      long s, e;
      adjust_region(&fa, p->start, p->end, p->strand == 1, &s, &e);
      sr[m].chr = td->chr[p->chr];
      sr[m].start = (int)s;
      sr[m].end = (int)e;
      sr[m].strand = p->strand == 1 ? 1 : 0;
      sr[m].id = m;
      m++;
    }
    char *freq_path;
    FILE *ff = open_out(o.prefix, ".tss.txt.freq.tsv", &freq_path);
    size_t clen = strlen(tss_path) + strlen(o.genome) + 64;
    char *acmd = xmalloc(clen);
    snprintf(acmd, clen, "annotatePeaks.pl %s %s -size %d -hist 1 -di", tss_path,
        o.genome, FREQ_SIZE);
    // homerTools freq counts the first 2000 bases of the 2001 bp windows,
    // so annotatePeaks.pl's last bin is always zero; by default all 2001.
    int maxlen = fixed(FIX_SEQUENCE) ? FREQ_SIZE + 1 : FREQ_SIZE;
    seqfreq_histogram(ff, fasta, sr, m, -FREQ_SIZE / 2, maxlen, acmd);
    debug_mark("frequencies");
    close_out(ff, freq_path);
    free(acmd);
    free(freq_path);
    free(sr);
  }

  free(tss_path);
  free(all_path);
  free(stats_path);
  free(rows);
  free(tier);
  if (o.gtf != NULL) annot_free(&ann, n);
  for (int w = 0; w < 4; w++) {
    if (w < 3) free(cs_counts[w]);
    if (w < 2) free(in_counts[w]);
    free(rna_counts[w]);
  }
  free(wsense);
  free(wanti);
  free(wup);
  free(wstab);
  free(cs_total);
  free(in_total);
  free(rna_total);
  tss_result_free(&res);
  tagdir_free(td);
  tagdir_free(ti);
  tagdir_free(tr);
  return EXIT_SUCCESS;
}
