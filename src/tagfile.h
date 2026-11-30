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

// Line reader for tag directory files. Everything that reads tags.tsv or
// tagInfo.txt goes through here, so that gzip-compressed tag files can later
// be supported by swapping the FILE handle for a zlib gzFile without touching
// the parsers. Lines are returned with fgets() semantics (a line longer than
// the buffer comes back in several pieces), because that is how HOMER reads
// them.

#ifndef CSRNATSS_TAGFILE_H
#define CSRNATSS_TAGFILE_H

#include <stdio.h>

typedef struct tagfile_s {
  FILE *fp;
  char *path;
} tagfile_t;

tagfile_t *tagfile_open(const char *path);
char *tagfile_gets(tagfile_t *tf, char *buf, int size);
void tagfile_close(tagfile_t *tf);

#endif
