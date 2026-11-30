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

// Output files, optionally gzip-compressed (-z). A compressed file is
// written to memory first and deflated on closing, with a fixed gzip header
// (no name, no time stamp, Unix as the system, like gzip -n), so the same
// content always gives the same bytes.

#ifndef CSRNATSS_OFILE_H
#define CSRNATSS_OFILE_H

#include <stdio.h>

typedef struct ofile_s ofile_t;

// Opens path (stdout when path is NULL) for writing, compressed if gz.
ofile_t *ofile_open(const char *path, int gz);
FILE *ofile_fp(ofile_t *o);

// Closes and frees o, quitting on a write error. With content non-NULL and
// a compressed file, *content receives the uncompressed text (to be freed)
// and *len its length; otherwise *content is NULL.
void ofile_close(ofile_t *o, char **content, size_t *len);

// The path with ".gz" appended when gz (to be freed)
char *ofile_name(const char *path, int gz);

#endif
