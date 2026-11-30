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

// Behaviour of the Perl side of HOMER that several commands rely on: Perl's
// number conversion and formatting, the deaths Perl raises in arithmetic,
// HomerConfig::readTagInfo, the coordinate arithmetic of adjustPeakFile.pl
// and annotatePeaks.pl's tag count normalization.

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "perlish.h"
#include "util.h"

#define NORM_VALUE 1e7   // annotatePeaks.pl $normValue

// Perl semantics --------------------------------------------------------------

// Perl's numeric value of a string: like strtod, except that hexadecimal
// notation is not recognised (it reads as 0).
double perl_num(const char *s) {
  if (s == NULL) return 0.0;
  const char *c = s;
  while (*c == ' ' || *c == '\t' || *c == '\n' || *c == '\r' || *c == '\f' || *c == '\v') c++;
  if (*c == '+' || *c == '-') c++;
  if (c[0] == '0' && (c[1] == 'x' || c[1] == 'X')) return 0.0;
  return strtod(s, NULL);
}

// Perl's default number formatting ("%.15g", with its own spelling of
// infinities and NaN).
const char *perl_fmt(double v, char *buf, size_t n) {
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
// log((a+pc)/(b+pc))/log(2.0) evaluated the way Perl does, including the
// fatal errors Perl raises for a zero denominator or a non-positive
// logarithm. HOMER dies at that point, before any output file is written.
double perl_log2_ratio(double a, double b, double pc, int line) {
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
char *perl_tag_total(const char *dir) {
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

static int is_int_str(const char *s) {
  char *end;
  if (s == NULL || *s == '\0') return 0;
  (void)strtol(s, &end, 10);
  return *end == '\0';
}

// "-size <#>" or "-size <#,#>" as adjustPeakFile.pl reads it. Only integer
// values are accepted here: HOMER would carry fractions into coordinates
// that later steps then drop or misread.
adjust_t adjust_spec(const char *spec, const char *what) {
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
void adjust_region(const adjust_t *a, long s, long e, int minus,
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

// getPeakTags prints each count with "%.2f"; annotatePeaks.pl multiplies
// that value by 1e7/total and prints it with "%.2f" again (or leaves it as
// it is for a total below 1).
void normalized_count(char *buf, size_t n, double count,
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

