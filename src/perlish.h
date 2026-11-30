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

// Perl-side HOMER behaviour shared by the commands (see perlish.c).

#ifndef CSRNATSS_PERLISH_H
#define CSRNATSS_PERLISH_H

#include <stddef.h>

#define SCRIPT "findcsRNATSS.pl"

// Perl's die exits with the current errno when it is set. Inside the loops
// that read annotatePeaks.pl output it is ENOTTY (25), left by Perl's own
// buffering check on the file handle, which is what findcsRNATSS.pl exits
// with there; at the division in the stats report errno is clear and the
// status is 255.
#define PERL_DIE_READING 25
#define PERL_DIE_PLAIN   255

double perl_num(const char *s);
const char *perl_fmt(double v, char *buf, size_t n);
double perl_log2_ratio(double a, double b, double pc, int line);
char *perl_tag_total(const char *dir);

// adjustPeakFile.pl -size (and -move): sizes are inclusive.
typedef struct {
  int ok;       // 0 if adjustPeakFile.pl would refuse the size (end < start)
  long move;
  long size;    // inclusive length
  long half;
} adjust_t;

adjust_t adjust_spec(const char *spec, const char *what);
void adjust_region(const adjust_t *a, long s, long e, int minus,
    long *ns, long *ne);

void normalized_count(char *buf, size_t n, double count, double total);

#endif
