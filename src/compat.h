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

// Behaviour switches. By default csrnatss fixes HOMER's bugs and
// nondeterminism; -homerCompat turns every fix off to reproduce HOMER
// byte for byte. CSRNATSS_FIXES (a comma-separated list of fix names, or
// "none") selects a subset, which the tests use to measure each fix alone.

#ifndef CSRNATSS_COMPAT_H
#define CSRNATSS_COMPAT_H

enum {
  // Sorts break ties on position, strand and ID instead of leaving them to
  // the C library's qsort() and HOMER's hash table order.
  FIX_TIES = 1u << 0,
  // mergePeaks -d: re-sort after resizing so every overlap is found.
  FIX_COBOUND = 1u << 1,
  // Ratios from unrounded normalized counts, not from their printed form.
  FIX_ROUNDING = 1u << 2,
  // Keep regions that start before the chromosome, which bed2pos.pl drops.
  FIX_NEGSTART = 1u << 3,
  // Sequences: count every position, N outside the chromosome, no CRs.
  FIX_SEQUENCE = 1u << 4,
  // No Perl deaths: -pseudoCount must be positive, the report is complete
  // (NA where undefined) when no cluster is valid.
  FIX_REPORT = 1u << 5,
  // A read at the start of several identical windows counts in all of them.
  FIX_EDGES = 1u << 6,
  // annotatePeaks.pl's gene table without the bug that resets a gene.
  FIX_GENES = 1u << 7,
  // findPeaks header: the tag threshold line HOMER never prints.
  FIX_HEADER = 1u << 8,
  // -noFilterRNA and -rnaseqStrand do what their help text says; HOMER
  // resets the first and never reads the second.
  FIX_RNAOPTS = 1u << 9,
  // Clusters that centring moves onto the same coordinates are reported
  // once (HOMER keeps every copy, about 10% of rows at -minDist 50).
  FIX_DUPS = 1u << 10,
  // A gzipped GTF is read; HOMER's parseGTF.pl opens it as text and finds no
  // features (with -homerCompat csrnatss refuses it instead).
  FIX_GTFGZ = 1u << 11,
  FIX_ALL = ~0u
};

extern unsigned int csr_fixes;

static inline int fixed(unsigned int fix) {
  return (csr_fixes & fix) != 0;
}

// Timing and memory milestones for development (CSRNATSS_DEBUG).
void debug_mark(const char *what);

// Applies -homerCompat (all fixes off) or CSRNATSS_FIXES.
void compat_set(int homer_compat);

#endif
