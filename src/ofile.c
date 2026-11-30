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
#include <zlib.h>
#include "ofile.h"
#include "util.h"

struct ofile_s {
  FILE *fp;
  char *path;           // NULL for stdout
  int gz;
  char *buf;            // open_memstream() buffer when gz
  size_t len;
};

ofile_t *ofile_open(const char *path, int gz) {
  ofile_t *o = xcalloc(1, sizeof(ofile_t));
  o->gz = gz;
  o->path = path ? strdup(path) : NULL;
  if (gz) {
    o->fp = open_memstream(&o->buf, &o->len);
    if (o->fp == NULL) quit("Out of memory");
  } else if (path == NULL) {
    o->fp = stdout;
  } else {
    o->fp = fopen(path, "w");
    if (o->fp == NULL) quit("Could not open %s for writing", path);
  }
  return o;
}

FILE *ofile_fp(ofile_t *o) {
  return o->fp;
}

char *ofile_name(const char *path, int gz) {
  size_t len = strlen(path) + 4;
  char *s = xmalloc(len);
  snprintf(s, len, "%s%s", path, gz ? ".gz" : "");
  return s;
}

static void deflate_to(FILE *out, const char *buf, size_t len, const char *what) {
  z_stream z;
  memset(&z, 0, sizeof(z));
  // 15 + 16: a gzip wrapper, whose header is set explicitly below
  if (deflateInit2(&z, Z_DEFAULT_COMPRESSION, Z_DEFLATED, 15 + 16, 8,
        Z_DEFAULT_STRATEGY) != Z_OK) quit("Could not start compressing %s", what);
  gz_header h;
  memset(&h, 0, sizeof(h));
  h.os = 3;
  deflateSetHeader(&z, &h);
  unsigned char chunk[1 << 16];
  z.next_in = (unsigned char *)buf;
  int rc;
  do {
    // avail_in is 32-bit; feed large buffers in pieces
    size_t take = len > (1u << 30) ? (1u << 30) : len;
    z.next_in = (unsigned char *)buf;
    z.avail_in = (unsigned int)take;
    buf += take;
    len -= take;
    int flush = len == 0 ? Z_FINISH : Z_NO_FLUSH;
    do {
      z.next_out = chunk;
      z.avail_out = sizeof(chunk);
      rc = deflate(&z, flush);
      if (rc == Z_STREAM_ERROR) quit("Could not compress %s", what);
      size_t got = sizeof(chunk) - z.avail_out;
      if (got && fwrite(chunk, 1, got, out) != got) quit("Error writing %s", what);
    } while (z.avail_out == 0);
  } while (len > 0);
  if (rc != Z_STREAM_END) quit("Could not compress %s", what);
  deflateEnd(&z);
}

void ofile_close(ofile_t *o, char **content, size_t *len) {
  const char *what = o->path ? o->path : "output";
  if (content) *content = NULL;
  if (o->gz) {
    if (fclose(o->fp) != 0) quit("Error writing %s", what);
    FILE *out = o->path ? fopen(o->path, "wb") : stdout;
    if (out == NULL) quit("Could not open %s for writing", o->path);
    deflate_to(out, o->buf, o->len, what);
    if (out != stdout ? fclose(out) != 0 : fflush(out) != 0) quit("Error writing %s", what);
    if (content) {
      *content = o->buf;
      *len = o->len;
    } else {
      free(o->buf);
    }
  } else if (o->fp == stdout) {
    if (fflush(stdout) != 0) quit("Error writing %s", what);
  } else if (fclose(o->fp) != 0) {
    quit("Error writing %s", what);
  }
  free(o->path);
  free(o);
}
