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

// Small pieces of HOMER behaviour that several modules depend on: the
// chromosome ordering (chrcmp), the string hash behind HOMER's Hashtable,
// its tab splitter, sscanf-compatible field parsing and the Poisson helpers
// from statistics.cpp.

#ifndef CSRNATSS_HOMERUTIL_H
#define CSRNATSS_HOMERUTIL_H

// HOMER's fgets() buffer for tag files and tagInfo.txt (SeqTag.cpp BUFFER).
#define HOMER_LINE_BUFFER 100000

// Hashtable sizes used by the PeakLibrary objects in findPeaks: the putative
// peak library is created with PeakLibrary(10000000) in
// TagLibrary::findPutativePeaks, every later one with the default
// PEAK_LIBRARY_DEFAULT_SIZE (SeqTag.h).
#define HOMER_PUTATIVE_HASH_SIZE 10000000u
#define HOMER_DEFAULT_HASH_SIZE   1000000u

// HOMER's chromosome comparison (chrcmp in SeqTag.cpp): names from its
// built-in list ("chr1", "chrX", ...) come first in list order, all other
// names follow in strcmp() order.
int homer_chrcmp(const char *c1, const char *c2);

// Hashtable::hashfunc (Hashtable.cpp). Keys come out of Hashtable::keys()
// ordered by (hash % table size, insertion order), which decides the input
// order of several qsort() calls whose comparators can tie.
unsigned int homer_hash(const char *str);

// split() from SeqTag.cpp: replaces tabs, newlines and carriage returns by
// NUL and records the start of every tab-separated column.
void homer_split(char *s, char **cols, int *ncols, int maxcols);

// Equivalents of sscanf(s, "%d", out) and sscanf(s, "%f", out): on failure
// the destination is left untouched, as HOMER relies on. Plain integers and
// integer-valued floats take a fast path, anything else goes to sscanf.
void homer_scan_int(const char *s, int *out);
void homer_scan_float(const char *s, float *out);

// statistics.cpp
double homer_log_poisson(int x, double lambda);
double homer_ilog_cumulative_poisson(int x, double lambda);

#endif
