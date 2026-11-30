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
#include "tagfile.h"

#define TAGFILE_GZBUFFER (256 * 1024)

tagfile_t *tagfile_open(const char *path) {
  gzFile gz = gzopen(path, "rb");
  if (gz == NULL) return NULL;
  gzbuffer(gz, TAGFILE_GZBUFFER);
  tagfile_t *tf = malloc(sizeof(tagfile_t));
  if (tf == NULL) {
    gzclose(gz);
    return NULL;
  }
  tf->gz = gz;
  tf->path = strdup(path);
  return tf;
}

// gzgets() stops after a newline or size - 1 bytes, exactly like fgets().
// At the end of the data gzerror() reports Z_OK; anything else (a corrupt
// or truncated gzip stream gives Z_DATA_ERROR or Z_BUF_ERROR) is fatal, so
// a damaged file can never pass for a shorter one.
char *tagfile_gets(tagfile_t *tf, char *buf, int size) {
  char *r = gzgets(tf->gz, buf, size);
  if (r == NULL) {
    int err = Z_OK;
    const char *msg = gzerror(tf->gz, &err);
    if (err != Z_OK) {
      fprintf(stderr, "[E::tagfile_gets] Error reading %s: %s\n", tf->path, msg);
      exit(EXIT_FAILURE);
    }
  }
  return r;
}

void tagfile_close(tagfile_t *tf) {
  if (tf == NULL) return;
  gzclose(tf->gz);
  free(tf->path);
  free(tf);
}
