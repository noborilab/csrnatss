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
#include "callcs.h"
#include "homerutil.h"
#include "seqfreq.h"
#include "tagdir.h"
#include "tsspeaks.h"
#include "util.h"

// Fixed values in findcsRNATSS.pl.
#define SENSE_SIZE_TSS     150   // $senseSizeTSS, the -size of the main count
#define MIN_CSRNA_RATIO    "7"   // $mincsRNAforRatioCal (only printed here)
#define FREQ_SIZE          2000  // $freqSize
#define NORM_VALUE         1e7   // annotatePeaks.pl $normValue
#define NA_THRESH          -1e10 // initial $inputThresh, $rnaThresh, ...
#define SCRIPT             "findcsRNATSS.pl"

// Options. Most are kept as the strings given on the command line, because
// the Perl script prints them verbatim; the defaults are what Perl prints
// for the numeric literals in the script (2.0 prints as "2").
typedef struct {
  const char *tagdir, *inputdir, *rnadir, *gtf, *prefix, *genome;
  const char *size, *ntag, *L, *mindist;
  const char *pseudo, *deflog2, *antisense, *sense, *rnaregion;
  const char *dist, *stable, *bi;
  int fisher;
} call_opts_t;

static void usage_call(FILE *fp) {
  fprintf(fp,
    "Usage: csrnatss call <csRNA tag directory> [options]\n"
    "\n"
    "Identifies TSS clusters like HOMER's findcsRNATSS.pl, for runs without\n"
    "gene annotation (no -gtf, and -genome none or a FASTA file). Writes\n"
    "<prefix>.tss.txt, <prefix>.alltss.txt, <prefix>.stats.txt and, with a\n"
    "FASTA genome, <prefix>.tss.txt.freq.tsv.\n"
    "\n"
    "Options (as in findcsRNATSS.pl):\n"
    "  -o, -prefix <prefix>    output prefix (default: out)\n"
    "  -i <input tag dir>      csRNA input library\n"
    "  -genome <fasta|none>    genome FASTA file, used for the frequency file\n"
    "  -size <#>               TSS cluster size for findPeaks (default 150)\n"
    "  -ntagThreshold <#>      minimum normalized tags per cluster (default 7)\n"
    "  -L <#>                  local fold enrichment for findPeaks (default 2)\n"
    "  -minDist <#>            minimum distance between clusters\n"
    "  -pseudoCount <#>        pseudo count for log2 ratios (default 1)\n"
    "  -defaultLog2Fold <#>    log2 fold over input required (default 1)\n"
    "  -antisenseRegion <#,#>  region for antisense signal (default -500,100)\n"
    "  -biThreshold <#>        antisense signal for bidirectional (default 2)\n"
    "  -dist, -stableThreshold, -senseRegion, -rnaRegion, -fisherExact,\n"
    "  -maxInputLog2Fold, -maxRNALog2Fold, -minDistDiff, -noFilterRNA,\n"
    "  -includeSingleExons, -metagene, -rnaseqStrand, -cpu\n"
    "                          accepted; without annotation they only change\n"
    "                          the report or have no effect, as in HOMER\n"
    "\n"
    "Not supported yet: -gtf, -rna, HOMER genome names and FASTA directories.\n");
}

// Perl semantics --------------------------------------------------------------

// Perl's numeric value of a string: like strtod, except that hexadecimal
// notation is not recognised (it reads as 0).
static double perl_num(const char *s) {
  if (s == NULL) return 0.0;
  const char *c = s;
  while (*c == ' ' || *c == '\t' || *c == '\n' || *c == '\r' || *c == '\f' || *c == '\v') c++;
  if (*c == '+' || *c == '-') c++;
  if (c[0] == '0' && (c[1] == 'x' || c[1] == 'X')) return 0.0;
  return strtod(s, NULL);
}

// Perl's default number formatting ("%.15g", with its own spelling of
// infinities and NaN).
static const char *perl_fmt(double v, char *buf, size_t n) {
  if (isnan(v)) {
    snprintf(buf, n, "NaN");
  } else if (isinf(v)) {
    snprintf(buf, n, v > 0 ? "Inf" : "-Inf");
  } else {
    snprintf(buf, n, "%.15g", v);
  }
  return buf;
}

// Perl's die exits with the current errno when it is set. Inside the loops
// that read annotatePeaks.pl output it is ENOTTY (25), left by Perl's own
// buffering check on the file handle, which is what findcsRNATSS.pl exits
// with there; at the division in the stats report errno is clear and the
// status is 255.
#define PERL_DIE_READING 25
#define PERL_DIE_PLAIN   255

// log((a+pc)/(b+pc))/log(2.0) evaluated the way Perl does, including the
// fatal errors Perl raises for a zero denominator or a non-positive
// logarithm. HOMER dies at that point, before any output file is written.
static double perl_log2_ratio(double a, double b, double pc, int line) {
  double den = b + pc;
  if (den == 0) {
    fprintf(stderr, "Illegal division by zero at %s line %d.\n", SCRIPT, line);
    exit(PERL_DIE_READING);
  }
  double r = (a + pc) / den;
  if (r <= 0) {
    fprintf(stderr, "Can't take log of %g at %s line %d.\n", r, SCRIPT, line);
    exit(PERL_DIE_READING);
  }
  return log(r) / log(2.0);
}

// HomerConfig::readTagInfo: the total is the third column of the second
// line of tagInfo.txt (or of a later line whose first column is "genome"),
// returned as the string found there.
static char *perl_tag_total(const char *dir) {
  size_t len = strlen(dir) + 32;
  char *path = xmalloc(len);
  snprintf(path, len, "%s//tagInfo.txt", dir);
  FILE *fp = fopen(path, "r");
  if (fp == NULL) quit("Could not open %s", path);
  char *total = strdup("0");
  char *line = NULL;
  size_t cap = 0;
  ssize_t got;
  int count = 0;
  while ((got = getline(&line, &cap, fp)) != -1) {
    count++;
    if (count < 2) continue;
    // chomp, then remove every \r
    if (got > 0 && line[got - 1] == '\n') line[--got] = '\0';
    char *w = line;
    for (char *r = line; *r; r++) if (*r != '\r') *w++ = *r;
    *w = '\0';
    char *f[3] = {line, NULL, NULL};
    int nf = 1;
    for (char *c = line; *c && nf < 3; c++) {
      if (*c == '\t') {
        *c = '\0';
        f[nf++] = c + 1;
      }
    }
    if (nf > 2) {
      char *t = strchr(f[2], '\t');
      if (t) *t = '\0';
    }
    if (count == 2 || strcmp(f[0], "genome") == 0) {
      free(total);
      total = strdup(nf > 2 ? f[2] : "");
    }
  }
  free(line);
  fclose(fp);
  free(path);
  return total;
}

// adjustPeakFile.pl ---------------------------------------------------------------

typedef struct {
  int ok;       // 0 if adjustPeakFile.pl would refuse the size (end < start)
  long move;
  long size;    // inclusive length
  long half;
} adjust_t;

static int is_int_str(const char *s) {
  char *end;
  if (s == NULL || *s == '\0') return 0;
  (void)strtol(s, &end, 10);
  return *end == '\0';
}

// "-size <#>" or "-size <#,#>" as adjustPeakFile.pl reads it. Only integer
// values are accepted here: HOMER would carry fractions into coordinates
// that later steps then drop or misread.
static adjust_t adjust_spec(const char *spec, const char *what) {
  adjust_t a;
  memset(&a, 0, sizeof(a));
  a.ok = 1;
  const char *comma = strchr(spec, ',');
  if (comma) {
    char *s1 = strndup(spec, comma - spec);
    // Perl's split drops nothing here; a third value would be ignored.
    char *s2 = strdup(comma + 1);
    char *c2 = strchr(s2, ',');
    if (c2) *c2 = '\0';
    if (!is_int_str(s1) || !is_int_str(s2)) {
      quit("%s must be one integer or two integers separated by a comma", what);
    }
    long a1 = strtol(s1, NULL, 10), a2 = strtol(s2, NULL, 10);
    free(s1);
    free(s2);
    if (a2 < a1) {
      a.ok = 0;
      return a;
    }
    a.move = (long)floor((a1 + a2) / 2.0);
    a.size = (a2 - a1) + 1;
    a.half = (long)floor((a.size - 1) / 2.0);
  } else {
    if (!is_int_str(spec)) quit("%s must be an integer", what);
    a.size = strtol(spec, NULL, 10) + 1;
    a.half = (long)floor((a.size - 1) / 2.0);
  }
  return a;
}

// The coordinate arithmetic of adjustPeakFile.pl for one region: move
// relative to the strand, centre (rounding half up on the minus strand),
// then resize.
static void adjust_region(const adjust_t *a, long s, long e, int minus,
    long *ns, long *ne) {
  if (minus) {
    s -= a->move;
    e -= a->move;
  } else {
    s += a->move;
    e += a->move;
  }
  double fp = (s + e) / 2.0;
  long center = (long)floor(fp);
  if (minus && fabs(fp - center) > 0.25) center++;
  s = center - a->half;
  e = s + a->size - 1;
  if (minus) {
    e = center + a->half;
    s = e - a->size + 1;
  }
  *ns = s;
  *ne = e;
}

// Quantification (annotatePeaks.pl -d, i.e. getPeakTags) ------------------------------

typedef struct {
  int start, end;      // getPeakTags window
  char strand;
  int keep;            // region present in annotatePeaks.pl's position file
} window_t;

// Counts, for every peak, the tags of one directory in the sense and
// antisense windows, as getPeakTags does: the regions of a chromosome are
// inserted in file order (the order of findPeaks' output), sorted three
// times by ChrPeaks::sort (after reading and after each of getPeakTags' two
// setPeakTagSize calls; each sort sees the same comparisons, but an unstable
// qsort of an already sorted array can still move tied regions) and then
// counted with ChrPeaks::countPeakTagsLowMemory. A chromosome without a tag
// file in the directory counts 0.
static void quantify(const tagdir_t *dir, const tss_result_t *res,
    const tagdir_t *cs, window_t *const *win, int nwin, double **out) {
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
  tss_peak_t *reg = xcalloc(n ? n : 1, sizeof(tss_peak_t));
  tss_peak_t **arr = xmalloc(sizeof(tss_peak_t *) * (n ? n : 1));
  int *idx = xmalloc(sizeof(int) * (n ? n : 1));
  chrtags_t ct;
  memset(&ct, 0, sizeof(ct));
  for (int c = 0; c < cs->nchr; c++) {
    int lo = first[c], hi = first[c + 1];
    if (lo == hi) continue;
    int dc = -1;
    for (int k = 0; k < dir->nchr; k++) {
      if (strcmp(dir->chr[k], cs->chr[c]) == 0) {
        dc = k;
        break;
      }
    }
    if (dc < 0) continue;
    tagdir_load_chr(dir, dc, &ct);
    for (int w = 0; w < nwin; w++) {
      int m = 0;
      for (int k = lo; k < hi; k++) {
        int i = order[k];
        const window_t *x = &win[w][i];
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
      // Remember which peak each region belongs to through the sorts.
      for (int k = 0; k < m; k++) reg[k].pid = idx[k];
      for (int t = 0; t < 3; t++) tss_sort_chr(arr, m);
      tss_count_tags(arr, m, &ct);
      for (int k = 0; k < m; k++) out[w][arr[k]->pid] = arr[k]->cnt;
    }
  }
  chrtags_free(&ct);
  free(reg);
  free(arr);
  free(idx);
  free(order);
  free(first);
}

// getPeakTags prints each count with "%.2f"; annotatePeaks.pl multiplies
// that value by 1e7/total and prints it with "%.2f" again (or leaves it as
// it is for a total below 1).
static void normalized_count(char *buf, size_t n, double count,
    double total) {
  char raw[64];
  snprintf(raw, sizeof(raw), "%.2f", count);
  if (total < 1) {
    snprintf(buf, n, "%s", raw);
    return;
  }
  double ratio = NORM_VALUE / total;
  snprintf(buf, n, "%.2f", perl_num(raw) * ratio);
}

// Main ------------------------------------------------------------------------------

typedef struct {
  char cs[48], in[48];          // csRNA, csRNAinput
  char rcs[48], rin[48];        // rev-csRNA, rev-csRNAinput
  char fold[40], revfold[40];
  int has_rev;
  int good;
  char status[32];
  int bi;
  char re[4];
} row_t;

static FILE *open_out(const char *prefix, const char *suffix, char **path) {
  size_t len = strlen(prefix) + strlen(suffix) + 1;
  *path = xmalloc(len);
  snprintf(*path, len, "%s%s", prefix, suffix);
  FILE *fp = fopen(*path, "w");
  if (fp == NULL) quit("Could not open %s for writing", *path);
  return fp;
}

static void close_out(FILE *fp, const char *path) {
  if (fclose(fp) != 0) quit("Error writing %s", path);
}

// A value in [0, 1) derived from the command line, printed where HOMER
// reports the random number behind its temporary file names. csrnatss uses
// no temporary files, and a fixed value keeps repeated runs identical.
static double run_number(const char *cmd) {
  unsigned long long h = 1469598103934665603ULL;
  for (const char *c = cmd; *c; c++) {
    h ^= (unsigned char)*c;
    h *= 1099511628211ULL;
  }
  return (double)(h >> 11) / 9007199254740992.0;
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

  // findcsRNATSS.pl's option loop. Options taking a value read the next
  // argument whatever it is, as the Perl script does.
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
    if (dst != NULL) {
      if (i + 1 >= argc) quit("Missing value for %s", a);
      *dst = argv[++i];
      continue;
    }
    // Options that only matter with annotation or RNA-seq, or not at all:
    // -minDistDiff and -maxInputLog2Fold are only used when thresholds are
    // learned from annotation, -noFilterRNA sets its flag to 0 in the Perl
    // script (so it never has an effect), -cpu only sets parallelism.
    if (strcmp(a, "-minDistDiff") == 0 || strcmp(a, "-maxRNALog2Fold") == 0 ||
        strcmp(a, "-maxInputLog2Fold") == 0 || strcmp(a, "-rnaseqStrand") == 0 ||
        strcmp(a, "-cpu") == 0) {
      if (i + 1 >= argc) quit("Missing value for %s", a);
      i++;
    } else if (strcmp(a, "-fisherExact") == 0) {
      o.fisher = 1;
    } else if (strcmp(a, "-metagene") == 0 || strcmp(a, "-includeSingleExons") == 0 ||
        strcmp(a, "-noFilterRNA") == 0) {
    } else if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
      usage_call(stdout);
      return EXIT_SUCCESS;
    } else {
      quit("Could not recognize option: \"%s\" (see csrnatss call -h)", a);
    }
  }

  if (o.gtf != NULL) {
    quit("-gtf is not supported yet (only runs without gene annotation)");
  }
  if (o.rnadir != NULL) quit("-rna is not supported yet");
  const char *fasta = NULL;
  if (strcmp(o.genome, "none") != 0 && o.genome[0] != '\0') {
    struct stat st;
    if (stat(o.genome, &st) != 0 || !S_ISREG(st.st_mode)) {
      quit("-genome must be 'none' or a FASTA file; %s is not a file (HOMER "
          "genome names and FASTA directories are not supported yet)", o.genome);
    }
    size_t gl = strlen(o.genome);
    // annotatePeaks.pl strips a trailing "r" from the genome argument (its
    // masked-genome convention), which breaks a FASTA path ending in r.
    if (gl > 0 && o.genome[gl - 1] == 'r') {
      quit("A FASTA path ending in 'r' is misread by annotatePeaks.pl as a "
          "masked genome request; rename %s", o.genome);
    }
    fasta = o.genome;
  }
  int have_input = o.inputdir != NULL && o.inputdir[0] != '\0';

  // Initial TSS clusters: findPeaks "$tagDir" -style tss -L $localFold
  // -size $tssSize -ntagThreshold $tagThreshold $minDist
  tss_params_t tp;
  tss_params_default(&tp);
  tss_params_set(&tp, "-L", o.L);
  tss_params_set(&tp, "-size", o.size);
  tss_params_set(&tp, "-ntagThreshold", o.ntag);
  if (o.mindist != NULL) tss_params_set(&tp, "-minDist", o.mindist);
  if (tp.peak_size < 1) quit("-size must be at least 1");

  tagdir_t *td = tagdir_open(o.tagdir);
  tagdir_t *ti = have_input ? tagdir_open(o.inputdir) : NULL;
  tss_result_t res;
  tss_cluster_run(&res, &tp, td);
  int n = res.npeaks;

  // Windows: annotatePeaks.pl -size 150 resizes with adjustPeakFile.pl and
  // getPeakTags counts -75..75 around the new centre; the antisense count
  // uses adjustPeakFile.pl -flipStrand -size $antisenseSize and counts the
  // whole region. Regions starting before position 0 are dropped by
  // bed2pos.pl, whose check for a peak file wants an unsigned start.
  adjust_t sense = adjust_spec("150", "-size");
  adjust_t anti = adjust_spec(o.antisense, "-antisenseRegion");
  int half_sense = SENSE_SIZE_TSS / 2;
  window_t *wsense = xmalloc(sizeof(window_t) * (n ? n : 1));
  window_t *wanti = xmalloc(sizeof(window_t) * (n ? n : 1));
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
      wanti[i].keep = s >= 0;
    }
  }

  window_t *wins[2] = {wsense, wanti};
  double *cs_counts[2], *in_counts[2];
  for (int w = 0; w < 2; w++) {
    cs_counts[w] = xmalloc(sizeof(double) * (n ? n : 1));
    in_counts[w] = xmalloc(sizeof(double) * (n ? n : 1));
  }
  quantify(td, &res, td, wins, 2, cs_counts);
  if (ti) quantify(ti, &res, td, wins, 2, in_counts);

  char *cs_total = perl_tag_total(o.tagdir);
  char *in_total = ti ? perl_tag_total(o.inputdir) : NULL;
  double cs_tot = perl_num(cs_total);
  double in_tot = in_total ? perl_num(in_total) : 0;

  double pc = perl_num(o.pseudo);
  double input_thresh = have_input ? perl_num(o.deflog2) : NA_THRESH;
  double bi_thresh = perl_num(o.bi);

  row_t *rows = xcalloc(n ? n : 1, sizeof(row_t));
  int noverinput = 0, noverrna = 0, noverboth = 0, nbi = 0;
  int ncodes_uu = 0, ncodes_u = 0;
  // The Perl script computes the fold over input for every cluster in the
  // second quantification pass (line 360) and the antisense ratio later
  // (line 994); either can die, before any output exists.
  for (int i = 0; i < n; i++) {
    row_t *r = &rows[i];
    normalized_count(r->cs, sizeof(r->cs), cs_counts[0][i], cs_tot);
    if (ti) {
      normalized_count(r->in, sizeof(r->in), in_counts[0][i], in_tot);
      perl_fmt(perl_log2_ratio(perl_num(r->cs), perl_num(r->in), pc, 360),
          r->fold, sizeof(r->fold));
    } else {
      snprintf(r->in, sizeof(r->in), "na");
      snprintf(r->fold, sizeof(r->fold), "na");
    }
  }
  for (int i = 0; i < n; i++) {
    row_t *r = &rows[i];
    if (!wanti[i].keep) continue;
    r->has_rev = 1;
    normalized_count(r->rcs, sizeof(r->rcs), cs_counts[1][i], cs_tot);
    if (ti) {
      normalized_count(r->rin, sizeof(r->rin), in_counts[1][i], in_tot);
    } else {
      snprintf(r->rin, sizeof(r->rin), "na");
    }
    perl_fmt(perl_log2_ratio(perl_num(r->cs), perl_num(r->rcs), pc, 994),
        r->revfold, sizeof(r->revfold));
  }
  for (int i = 0; i < n; i++) {
    row_t *r = &rows[i];
    int good = 1;
    snprintf(r->status, sizeof(r->status), "FP");
    if (!ti || perl_num(r->fold) > input_thresh) {
      noverinput++;
    } else {
      good = 0;
      strcat(r->status, "-overInput");
    }
    noverrna++;   // no RNA-seq: the RNA fold is always 'na'
    if (good) {
      noverboth++;
      snprintf(r->status, sizeof(r->status), "valid");
    }
    r->good = good;
    // Without RNA-seq every cluster is "unstable" (U); a second U is added
    // for bidirectional clusters because the antisense RNA level is 'na'.
    r->bi = r->has_rev && perl_num(r->rcs) > bi_thresh;
    snprintf(r->re, sizeof(r->re), r->bi ? "UU" : "U");
    if (good) {
      if (r->bi) {
        nbi++;
        ncodes_uu++;
      } else {
        ncodes_u++;
      }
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
    "\tDistance to 1st Splice Donor\t1st Splice Donor Sequence\n";
  fputs(header, ftss);
  fputs(header, fall);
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
      // Columns from the initial annotatePeaks.pl call: the score and focus
      // ratio as findPeaks printed them, no annotation, distance NA.
      fprintf(fp, "TSS-%s:%d-%d,%c\t%s\t%d\t%d\t%c\t%s\t%.3f", chr, p->start,
          p->end, dir, chr, p->start, p->end, dir, vbuf, p->focus_ratio);
      fprintf(fp, "\t%s\t%s\tna\tother\tna\t%s\tna\tna\t", r->cs, r->in, r->fold);
      if (r->has_rev) {
        fprintf(fp, "\t%s\t%s\tna\t%s", r->rcs, r->rin, r->revfold);
      } else {
        fprintf(fp, "\tna\tna\tna\tna");
      }
      fprintf(fp, "\t\tNA\t\tNA\t\t%s\tdistal\tunstable\t%s\t%s\t\t\n", r->status,
          r->bi ? "bidirectional" : "unidirectional", r->re);
    }
  }
  close_out(ftss, tss_path);
  close_out(fall, all_path);

  // <prefix>.stats.txt
  char *stats_path;
  FILE *fs = open_out(o.prefix, ".stats.txt", &stats_path);
  fprintf(fs, "cmd = %s\n\n", cmd);
  fprintf(fs, "Total csRNA reads: %s (%s)\n", cs_total, o.tagdir);
  if (ti) fprintf(fs, "Total input reads: %s (%s)\n", in_total, o.inputdir);
  int ntss = noverboth;
  fprintf(fs, "\ntotal putative TSS clusters\t%d\n", n);
  fprintf(fs, "Valid TSS clusters\t%d\n", ntss);
  fprintf(fs, "\ttotal over input\t%d\n", noverinput);
  fprintf(fs, "\ttotal over rna  \t%d\n", noverrna);
  fprintf(fs, "\ttotal over both \t%d\n", noverboth);
  if (ntss == 0) {
    // The next line divides by the number of valid clusters; Perl dies
    // there, so the report stops here and nothing later is written.
    close_out(fs, stats_path);
    fprintf(stderr, "Illegal division by zero at %s line 1162.\n", SCRIPT);
    return PERL_DIE_PLAIN;
  }
  fprintf(fs, "\nFraction Promoter-Distal TSS clusters: %.2lf%%\n", (double)ntss / ntss * 100);
  fprintf(fs, "Fraction of stable transcript TSS clusters: %.2lf%%\n", 0.0 / ntss * 100);
  fprintf(fs, "Fraction of bidirectional TSS clusters: %.2lf%%\n", (double)nbi / ntss * 100);
  fprintf(fs, "Regulatory Element Configurations of each TSS cluster:\n");
  const char *codes[] = {"SS", "SU", "S", "US", "UU", "U"};
  for (int k = 0; k < 6; k++) {
    int v = k == 4 ? ncodes_uu : k == 5 ? ncodes_u : 0;
    fprintf(fs, "\t%s: %d (%.2lf%%)\n", codes[k], v, (double)v / ntss * 100);
  }
  char nb[64];
  fprintf(fs, "\nvs. Input (-i):\n");
  fprintf(fs, "\tlog2 fold vs. input: %s\n",
      have_input ? o.deflog2 : perl_fmt(NA_THRESH, nb, sizeof(nb)));
  fprintf(fs, "\tMaximum CDF difference: %s\n", perl_fmt(NA_THRESH, nb, sizeof(nb)));
  fprintf(fs, "\tTotal TP (tss) regions: 0\n");
  fprintf(fs, "\tTotal FP (exon) regions: 0\n");
  fprintf(fs, "\nvs. RNA-seq (-rna):\n");
  fprintf(fs, "\tlog2 fold vs. rna: %s\n", perl_fmt(NA_THRESH, nb, sizeof(nb)));
  fprintf(fs, "\tMaximum CDF difference: %s\n", perl_fmt(NA_THRESH, nb, sizeof(nb)));
  fprintf(fs, "\tTotal TP (tss) regions: 0\n");
  fprintf(fs, "\tTotal FP (exon) regions: 0\n");
  fprintf(fs, "Normalized tag threshold used for initial TSS cluster calls: %s\n", o.ntag);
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
  close_out(fs, stats_path);

  // The Perl script echoes the report to stderr.
  FILE *rf = fopen(stats_path, "r");
  if (rf != NULL) {
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), rf)) > 0) fwrite(buf, 1, got, stderr);
    fclose(rf);
  }

  // <prefix>.tss.txt.freq.tsv: annotatePeaks.pl <prefix>.tss.txt <genome>
  // -size 2000 -hist 1 -di, on the valid clusters.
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
      m++;
    }
    char *freq_path;
    FILE *ff = open_out(o.prefix, ".tss.txt.freq.tsv", &freq_path);
    size_t clen = strlen(tss_path) + strlen(o.genome) + 64;
    char *acmd = xmalloc(clen);
    snprintf(acmd, clen, "annotatePeaks.pl %s %s -size %d -hist 1 -di", tss_path,
        o.genome, FREQ_SIZE);
    seqfreq_histogram(ff, fasta, sr, m, -FREQ_SIZE / 2, FREQ_SIZE, acmd);
    close_out(ff, freq_path);
    free(acmd);
    free(freq_path);
    free(sr);
  }

  free(tss_path);
  free(all_path);
  free(stats_path);
  free(rows);
  for (int w = 0; w < 2; w++) {
    free(cs_counts[w]);
    free(in_counts[w]);
  }
  free(wsense);
  free(wanti);
  free(cs_total);
  free(in_total);
  tss_result_free(&res);
  tagdir_free(td);
  tagdir_free(ti);
  return EXIT_SUCCESS;
}
