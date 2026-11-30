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

#include <dirent.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include "compat.h"
#include "homerutil.h"
#include "tagdir.h"
#include "tagfile.h"
#include "util.h"

#define MAX_COLS 16

static char **sort_names = NULL;

static int chrcmp_index(const void *a, const void *b) {
  return homer_chrcmp(sort_names[*(const int *)a], sort_names[*(const int *)b]);
}

// TagLibrary::readTagInfo, keeping only what matters for -style tss, which
// fixes the fragment length at 1 and always sets a peak size.
static void read_tag_info(tagdir_t *td) {
  size_t len = strlen(td->dir);
  char *path = xmalloc(len + 16);
  snprintf(path, len + 16, "%s/tagInfo.txt", td->dir);
  tagfile_t *tf = tagfile_open(path);
  if (tf == NULL) {
    quit("Could not open tag information file: %s (not a valid tag directory?)",
        path);
  }
  char *buf = xmalloc(HOMER_LINE_BUFFER);
  char *cols[MAX_COLS];
  int ncols;
  while (tagfile_gets(tf, buf, HOMER_LINE_BUFFER) != NULL) {
    homer_split(buf, cols, &ncols, MAX_COLS);
    char *l0 = cols[0];
    if (strncmp(l0, "genome=", 7) == 0) {
      free(td->genome);
      td->genome = strdup(l0 + 7);
      if (ncols > 2) {
        (void)sscanf(cols[1], "%lld", &td->total_positions);
        (void)sscanf(cols[2], "%lf", &td->total_tags);
      }
    } else if (strncmp(l0, "pairedEnd=true", 14) == 0) {
      td->paired_end = 1;
    } else if (strncmp(l0, "mC=true", 7) == 0) {
      td->methyl_c = 1;
    } else if (strncmp(l0, "restrictionSite=", 16) == 0) {
    } else if (strncmp(l0, "name=", 5) == 0) {
    } else if (strncmp(l0, "cmd=", 4) == 0) {
    } else if (strncmp(l0, "singleTagFile=true", 18) == 0) {
      td->single_file = 1;
    } else if (strncmp(l0, "fragmentLengthEstimate=", 23) == 0) {
    } else if (strncmp(l0, "gsizeEstimate=", 14) == 0) {
      (void)sscanf(l0 + 14, "%lld", &td->gsize_estimate);
    } else if (strncmp(l0, "peakSizeEstimate=", 17) == 0) {
    } else if (strncmp(l0, "averageTagLength=", 17) == 0) {
    } else if (strncmp(l0, "averageTagsPerPosition=", 23) == 0) {
    } else if (strncmp(l0, "Estimated Fragment Length=", 26) == 0) {
    } else if (strncmp(l0, "genome", 6) == 0 && ncols > 2) {
      (void)sscanf(cols[1], "%lld", &td->total_positions);
      (void)sscanf(cols[2], "%lf", &td->total_tags);
    }
  }
  free(buf);
  tagfile_close(tf);
  free(path);
}

tagdir_t *tagdir_open(const char *dir) {
  tagdir_t *td = xcalloc(1, sizeof(tagdir_t));
  td->dir = strdup(dir);
  read_tag_info(td);
  if (td->single_file) {
    quit("%s uses a single genome.tags.tsv file (singleTagFile=true), which is "
        "not supported yet", dir);
  }
  if (td->methyl_c) {
    quit("%s is a methylation (mC) tag directory, which is not supported", dir);
  }
  DIR *d = opendir(dir);
  if (d == NULL) quit("Could not open directory %s", dir);
  struct dirent *e;
  int cap = 0;
  int *gz = NULL;
  while ((e = readdir(d)) != NULL) {
    // TagLibrary::readTagDirectory matches on the suffix, so ".tags.tsv"
    // alone is chromosome "". The .gz variant is our own addition.
    const char *f = e->d_name;
    size_t flen = strlen(f);
    size_t clen;
    int is_gz;
    if (flen >= 9 && strcmp(".tags.tsv", f + flen - 9) == 0) {
      clen = flen - 9;
      is_gz = 0;
    } else if (flen >= 12 && strcmp(".tags.tsv.gz", f + flen - 12) == 0) {
      clen = flen - 12;
      is_gz = 1;
    } else {
      continue;
    }
    int dup = -1;
    for (int i = 0; i < td->nchr; i++) {
      if (strlen(td->chr[i]) == clen && strncmp(td->chr[i], f, clen) == 0) {
        dup = i;
        break;
      }
    }
    if (dup >= 0) {
      quit("%s has both %.*s.tags.tsv and %.*s.tags.tsv.gz; remove one of them",
          dir, (int)clen, f, (int)clen, f);
    }
    if (td->nchr == cap) {
      cap = cap ? cap * 2 : 64;
      td->chr = xrealloc(td->chr, sizeof(char *) * cap);
      gz = xrealloc(gz, sizeof(int) * cap);
    }
    td->chr[td->nchr] = xmalloc(clen + 1);
    memcpy(td->chr[td->nchr], f, clen);
    td->chr[td->nchr][clen] = '\0';
    gz[td->nchr] = is_gz;
    td->nchr++;
  }
  closedir(d);
  // chrcmp is a total order on distinct names, so qsort() is safe here.
  int *idx = xmalloc(sizeof(int) * (td->nchr ? td->nchr : 1));
  for (int i = 0; i < td->nchr; i++) idx[i] = i;
  sort_names = td->chr;
  if (td->nchr > 1) qsort(idx, td->nchr, sizeof(int), chrcmp_index);
  char **chr = xmalloc(sizeof(char *) * (td->nchr ? td->nchr : 1));
  td->path = xmalloc(sizeof(char *) * (td->nchr ? td->nchr : 1));
  size_t dlen = strlen(dir);
  for (int i = 0; i < td->nchr; i++) {
    chr[i] = td->chr[idx[i]];
    size_t plen = dlen + strlen(chr[i]) + 16;
    td->path[i] = xmalloc(plen);
    snprintf(td->path[i], plen, "%s/%s.tags.tsv%s", dir, chr[i],
        gz[idx[i]] ? ".gz" : "");
  }
  free(td->chr);
  td->chr = chr;
  free(idx);
  free(gz);
  return td;
}

void tagdir_free(tagdir_t *td) {
  if (td == NULL) return;
  for (int i = 0; i < td->nchr; i++) {
    free(td->chr[i]);
    free(td->path[i]);
  }
  free(td->chr);
  free(td->path);
  free(td->genome);
  free(td->dir);
  free(td);
}

int homer_cmp_tags(const void *a, const void *b) {
  int ap = ((const homer_tag_t *)a)->p;
  int bp = ((const homer_tag_t *)b)->p;
  if (ap < bp) return -1;
  if (ap > bp) return 1;
  char ad = ((const homer_tag_t *)a)->d;
  char bd = ((const homer_tag_t *)b)->d;
  if (ad < bd) return -1;
  if (ad > bd) return 1;
  if (fixed(FIX_TIES)) {
    int al = ((const homer_tag_t *)a)->len, bl = ((const homer_tag_t *)b)->len;
    if (al != bl) return al < bl ? -1 : 1;
    float av = ((const homer_tag_t *)a)->v, bv = ((const homer_tag_t *)b)->v;
    if (av != bv) return av < bv ? -1 : 1;
    return 0;
  }
  // HOMER compares the lengths as char, i.e. modulo 256.
  char al = (char)((const homer_tag_t *)a)->len;
  char bl = (char)((const homer_tag_t *)b)->len;
  if (al < bl) return -1;
  if (al > bl) return 1;
  return 0;
}

// ChrTags::readTagFile and optimizeTags. Sorted files are used as they are,
// duplicates included, because optimizedFlag makes optimizeTags return
// early; paired-end directories set optimizeOverride and are always merged.
void tagdir_load_chr(const tagdir_t *td, int i, chrtags_t *ct) {
  const char *path = td->path[i];
  tagfile_t *tf = tagfile_open(path);
  ct->n = 0;
  ct->total_tags = 0.0;
  ct->apparent_size = 0;
  if (tf == NULL) {
    warn("Could not open %s", path);
    return;
  }
  char *buf = xmalloc(HOMER_LINE_BUFFER);
  char *cols[MAX_COLS];
  int ncols;
  // These persist across lines, so an unparsable field keeps the previous
  // value.
  int pos = 0, dir = 0, tlen = -1;
  float count = 0;
  int sorted = 1;
  int last_pos = -1000000000;
  while (tagfile_gets(tf, buf, HOMER_LINE_BUFFER) != NULL) {
    homer_split(buf, cols, &ncols, MAX_COLS);
    if (ncols < 5) continue;
    homer_scan_int(cols[2], &pos);
    homer_scan_int(cols[3], &dir);
    homer_scan_float(cols[4], &count);
    tlen = -1;
    if (ncols > 5) homer_scan_int(cols[5], &tlen);
    if (pos > ct->apparent_size) ct->apparent_size = pos;
    if (ct->n == ct->cap) {
      ct->cap = ct->cap ? ct->cap * 2 : 65536;
      ct->tags = xrealloc(ct->tags, sizeof(homer_tag_t) * ct->cap);
    }
    homer_tag_t *t = &ct->tags[ct->n++];
    memset(t, 0, sizeof(homer_tag_t));
    t->p = pos;
    t->d = (char)dir;
    t->len = tlen;
    t->v = count;
    if (pos < last_pos) sorted = 0;
    last_pos = pos;
  }
  free(buf);
  tagfile_close(tf);

  if (ct->n == 0) return;
  double total = 0.0;
  for (int j = 0; j < ct->n; j++) total += ct->tags[j].v;
  ct->total_tags = total;
  if (fixed(FIX_TIES)) {
    // Sort and merge unless the records are already in order with no
    // repeated (position, strand, length), so the result does not depend
    // on record order in the file.
    int ordered = 1;
    for (int j = 1; j < ct->n && ordered; j++) {
      const homer_tag_t *a = &ct->tags[j - 1], *b = &ct->tags[j];
      if (a->p > b->p || (a->p == b->p && (a->d > b->d ||
          (a->d == b->d && a->len >= b->len)))) ordered = 0;
    }
    if (ordered) return;
  } else if (sorted && !td->paired_end) {
    return;
  }

  qsort(ct->tags, ct->n, sizeof(homer_tag_t), homer_cmp_tags);
  int last = 0;
  for (int j = 1; j < ct->n; j++) {
    homer_tag_t *a = &ct->tags[j], *b = &ct->tags[j - 1];
    if (a->p == b->p && a->d == b->d && a->len == b->len) {
      ct->tags[last].v += a->v;
    } else {
      last++;
      if (last == j) continue;
      ct->tags[last] = *a;
    }
  }
  ct->n = last + 1;
  total = 0.0;
  for (int j = 0; j < ct->n; j++) total += ct->tags[j].v;
  ct->total_tags = total;
}

long *tagdir_file_sizes(const tagdir_t *td) {
  long *w = xcalloc(td->nchr ? td->nchr : 1, sizeof(long));
  for (int i = 0; i < td->nchr; i++) {
    struct stat st;
    if (stat(td->path[i], &st) == 0) w[i] = (long)st.st_size;
  }
  return w;
}

void chrtags_free(chrtags_t *ct) {
  free(ct->tags);
  ct->tags = NULL;
  ct->n = ct->cap = 0;
}
