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

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>
#include <sys/time.h>
#include "compat.h"
#include "util.h"

unsigned int csr_fixes = FIX_ALL;

static const struct {
  const char *name;
  unsigned int bit;
} fix_names[] = {
  {"all", FIX_ALL},
  {"ties", FIX_TIES},
  {"cobound", FIX_COBOUND},
  {"rounding", FIX_ROUNDING},
  {"negstart", FIX_NEGSTART},
  {"sequence", FIX_SEQUENCE},
  {"report", FIX_REPORT},
  {"edges", FIX_EDGES},
  {"genes", FIX_GENES},
  {"header", FIX_HEADER},
  {"rnaopts", FIX_RNAOPTS},
  {"dups", FIX_DUPS},
  {"gtfgz", FIX_GTFGZ},
};

void compat_set(int homer_compat) {
  if (homer_compat) {
    csr_fixes = 0;
    return;
  }
  const char *env = getenv("CSRNATSS_FIXES");
  if (env == NULL) return;
  csr_fixes = 0;
  char *list = strdup(env);
  for (char *tok = strtok(list, ","); tok; tok = strtok(NULL, ",")) {
    if (strcmp(tok, "none") == 0) continue;
    int found = 0;
    for (size_t i = 0; i < sizeof(fix_names) / sizeof(fix_names[0]); i++) {
      if (strcmp(tok, fix_names[i].name) == 0) {
        csr_fixes |= fix_names[i].bit;
        found = 1;
      }
    }
    if (!found) quit("Unknown fix in CSRNATSS_FIXES: %s", tok);
  }
  free(list);
}

// With CSRNATSS_DEBUG set, prints the elapsed time and peak resident size
// at a milestone.
void debug_mark(const char *what) {
  static double t0 = -1;
  if (getenv("CSRNATSS_DEBUG") == NULL) return;
  struct timeval tv;
  gettimeofday(&tv, NULL);
  double t = tv.tv_sec + tv.tv_usec / 1e6;
  if (t0 < 0) t0 = t;
  struct rusage ru;
  getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
  double mb = ru.ru_maxrss / 1048576.0;   // bytes
#else
  double mb = ru.ru_maxrss / 1024.0;      // kilobytes
#endif
  fprintf(stderr, "[debug] %-24s %8.2f s %8.1f MB\n", what, t - t0, mb);
}
