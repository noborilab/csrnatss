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

#ifndef CSRNATSS_HOMERUTIL_H
#define CSRNATSS_HOMERUTIL_H

// SeqTag.cpp BUFFER, HOMER's fgets() size for tag files and tagInfo.txt
#define HOMER_LINE_BUFFER 100000

// PeakLibrary hash sizes, PeakLibrary(10000000) in
// TagLibrary::findPutativePeaks and PEAK_LIBRARY_DEFAULT_SIZE everywhere else
#define HOMER_PUTATIVE_HASH_SIZE 10000000u
#define HOMER_DEFAULT_HASH_SIZE   1000000u

// chrcmp (SeqTag.cpp) puts names from HOMER's built-in list first, in list
// order, and the rest after them in strcmp() order.
int homer_chrcmp(const char *c1, const char *c2);

// Hashtable::hashfunc. Hashtable::keys() returns keys by (hash % size,
// insertion order), which sets the input order of several tied qsort() calls.
unsigned int homer_hash(const char *str);

// split() from SeqTag.cpp
void homer_split(char *s, char **cols, int *ncols, int maxcols);

// sscanf(s, "%d"/"%f", out), leaving out untouched on failure as HOMER
// relies on.
void homer_scan_int(const char *s, int *out);
void homer_scan_float(const char *s, float *out);

// statistics.cpp
double homer_log_poisson(int x, double lambda);
double homer_ilog_cumulative_poisson(int x, double lambda);

#endif
