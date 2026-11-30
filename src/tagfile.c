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

#include <stdlib.h>
#include <string.h>
#include "tagfile.h"

tagfile_t *tagfile_open(const char *path) {
  FILE *fp = fopen(path, "r");
  if (fp == NULL) return NULL;
  tagfile_t *tf = malloc(sizeof(tagfile_t));
  if (tf == NULL) {
    fclose(fp);
    return NULL;
  }
  tf->fp = fp;
  tf->path = strdup(path);
  return tf;
}

char *tagfile_gets(tagfile_t *tf, char *buf, int size) {
  return fgets(buf, size, tf->fp);
}

void tagfile_close(tagfile_t *tf) {
  if (tf == NULL) return;
  fclose(tf->fp);
  free(tf->path);
  free(tf);
}
