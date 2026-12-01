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

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include "annot.h"
#include "compat.h"
#include "homerutil.h"
#include "ofile.h"
#include "perlish.h"
#include "pool.h"
#include "seqfreq.h"
#include "util.h"

// Fixed values in findcsRNATSS.pl
#define GTF_TSS_SIZE       "400"   // $gtfTssSize
#define MIN_CSRNA_RATIO    7       // $mincsRNAforRatioCal
#define EPS                1e-7    // $eps
#define PARSEGTF_BUFFER    2000    // parseGTF.pl $bufferSize

// Utilities -------------------------------------------------------------------

// String -> int map with open addressing
typedef struct {
  char **keys;
  int *vals;
  size_t cap, n;
} strmap_t;

static unsigned long long fnv(const char *s) {
  unsigned long long h = 1469598103934665603ULL;
  for (; *s; s++) {
    h ^= (unsigned char)*s;
    h *= 1099511628211ULL;
  }
  return h;
}

static void strmap_init(strmap_t *m, size_t hint) {
  m->cap = 64;
  while (m->cap < hint * 2) m->cap *= 2;
  m->keys = xcalloc(m->cap, sizeof(char *));
  m->vals = xmalloc(sizeof(int) * m->cap);
  m->n = 0;
}

static void strmap_free(strmap_t *m) {
  for (size_t i = 0; i < m->cap; i++) free(m->keys[i]);
  free(m->keys);
  free(m->vals);
}

static int *strmap_slot(strmap_t *m, const char *k, int create) {
  if (create && (m->n + 1) * 2 > m->cap) {
    strmap_t big;
    big.cap = m->cap * 2;
    big.keys = xcalloc(big.cap, sizeof(char *));
    big.vals = xmalloc(sizeof(int) * big.cap);
    big.n = m->n;
    for (size_t i = 0; i < m->cap; i++) {
      if (!m->keys[i]) continue;
      size_t j = fnv(m->keys[i]) & (big.cap - 1);
      while (big.keys[j]) j = (j + 1) & (big.cap - 1);
      big.keys[j] = m->keys[i];
      big.vals[j] = m->vals[i];
    }
    free(m->keys);
    free(m->vals);
    *m = big;
  }
  size_t j = fnv(k) & (m->cap - 1);
  while (m->keys[j]) {
    if (strcmp(m->keys[j], k) == 0) return &m->vals[j];
    j = (j + 1) & (m->cap - 1);
  }
  if (!create) return NULL;
  m->keys[j] = strdup(k);
  m->vals[j] = -1;
  m->n++;
  return &m->vals[j];
}

static int strmap_get(strmap_t *m, const char *k) {
  int *v = strmap_slot(m, k, 0);
  return v ? *v : -1;
}

static void strmap_put(strmap_t *m, const char *k, int v) {
  *strmap_slot(m, k, 1) = v;
}

// Interned chromosome names
static strmap_t chrmap;
static char **chrnames;
static int nchrnames, capchrnames;

static int chr_id(const char *name) {
  int id = strmap_get(&chrmap, name);
  if (id >= 0) return id;
  if (nchrnames == capchrnames) {
    capchrnames = capchrnames ? capchrnames * 2 : 64;
    chrnames = xrealloc(chrnames, sizeof(char *) * capchrnames);
  }
  chrnames[nchrnames] = strdup(name);
  strmap_put(&chrmap, name, nchrnames);
  return nchrnames++;
}

// Region names, shared by every copy of a region set
typedef struct arena_chunk_s {
  struct arena_chunk_s *next;
  size_t used, size;
  char data[];
} arena_chunk_t;

static arena_chunk_t *arena;

static char *arena_strdup(const char *s) {
  size_t len = strlen(s) + 1;
  if (arena == NULL || arena->used + len > arena->size) {
    size_t size = len > (1 << 20) ? len : (1 << 20);
    arena_chunk_t *c = xmalloc(sizeof(arena_chunk_t) + size);
    c->next = arena;
    c->used = 0;
    c->size = size;
    arena = c;
  }
  char *p = arena->data + arena->used;
  memcpy(p, s, len);
  arena->used += len;
  return p;
}

static void arena_free(void) {
  while (arena) {
    arena_chunk_t *n = arena->next;
    free(arena);
    arena = n;
  }
}

// A line of a HOMER peak file
typedef struct {
  const char *name;   // arena string
  int chr;
  long s, e;
  char strand;        // 0 = +, 1 = -
  float focus;
} reg_t;

typedef struct {
  reg_t *r;
  int n, cap;
} regv_t;

static reg_t *regv_add(regv_t *v, const char *name, int chr, long s, long e,
    char strand) {
  if (v->n == v->cap) {
    v->cap = v->cap ? v->cap * 2 : 1024;
    v->r = xrealloc(v->r, sizeof(reg_t) * v->cap);
  }
  reg_t *r = &v->r[v->n++];
  r->name = name;
  r->chr = chr;
  r->s = s;
  r->e = e;
  r->strand = strand;
  r->focus = 0;
  return r;
}

static void regv_free(regv_t *v) {
  free(v->r);
  v->r = NULL;
  v->n = v->cap = 0;
}

static void regv_append(regv_t *dst, const regv_t *src) {
  for (int i = 0; i < src->n; i++) {
    const reg_t *r = &src->r[i];
    regv_add(dst, r->name, r->chr, r->s, r->e, r->strand)->focus = r->focus;
  }
}

// parseGTF.pl -----------------------------------------------------------------

typedef struct {
  const char *g, *t;
  int chr;
  long s, e;
  char d;
  long idx;
} gtfline_t;

static int cmp_gtfline(const void *a, const void *b) {
  const gtfline_t *x = a, *y = b;
  int c = strcmp(chrnames[x->chr], chrnames[y->chr]);
  if (c) return c;
  c = strcmp(x->g, y->g);
  if (c) return c;
  c = strcmp(x->t, y->t);
  if (c) return c;
  if (x->s != y->s) return x->s < y->s ? -1 : 1;
  if (x->e != y->e) return x->e < y->e ? -1 : 1;
  // Perl's sort is stable.
  return x->idx < y->idx ? -1 : x->idx > y->idx;
}

typedef struct {
  int chr;
  char d;
  long s, e;
  long *ex;   // exon starts and ends, in input order
  int n, cap;
} gene_t;

typedef struct {
  char *id;
  int gene;
} genekey_t;

static int cmp_genekey(const void *a, const void *b) {
  return strcmp(((const genekey_t *)a)->id, ((const genekey_t *)b)->id);
}

// Perl's split, dropping trailing empty fields; returns the field count.
static int perl_split(char *s, char sep, char **f, int max) {
  int n = 0;
  char *p = s;
  f[n++] = p;
  for (; *p; p++) {
    if (*p == sep) {
      *p = '\0';
      if (n < max) f[n++] = p + 1;
    }
  }
  while (n > 0 && f[n - 1][0] == '\0') n--;
  return n;
}

#define ANN_NATT 7
static const char *ann_att[ANN_NATT] = {"transcript_id", "gene_id", "gene_name",
  "gene_type", "gene_biotype", "transcript_type", "transcript_biotype"};

struct annrec_s {
  char *id;
  char *v[ANN_NATT];
};

typedef struct {
  regv_t tss;     // parseGTF.pl <gtf> tss
  regv_t exons;   // parseGTF.pl <gtf> exons
  char *cls;      // per exon: egrep class of its printed line (s, f, o)
  // parseGTF.pl anntable records in order of first appearance
  strmap_t annmap;
  struct annrec_s *ann;
  int nann;
  // annotatePeaks.pl's %acc2gene and %gene
  strmap_t acc;   // -> index into gene_ids
  strmap_t genemap;
  char **gene_ids, **gene_names, **gene_types;
  int ngenes;
} gtfdata_t;

static char *strip_version(const char *s) {
  // s/\.\d+$//
  char *r = strdup(s);
  size_t l = strlen(r);
  size_t i = l;
  while (i > 0 && r[i - 1] >= '0' && r[i - 1] <= '9') i--;
  if (i < l && i > 0 && r[i - 1] == '.') r[i - 1] = '\0';
  return r;
}

static int ann_record(gtfdata_t *g, const char *id) {
  int k = strmap_get(&g->annmap, id);
  if (k >= 0) return k;
  k = g->nann++;
  g->ann = xrealloc(g->ann, sizeof(struct annrec_s) * g->nann);
  g->ann[k].id = strdup(id);
  for (int x = 0; x < ANN_NATT; x++) g->ann[k].v[x] = NULL;
  strmap_put(&g->annmap, id, k);
  return k;
}

static int gene_new(gtfdata_t *g, const char *key, const char *name,
    const char *type) {
  int k = strmap_get(&g->genemap, key);
  if (k < 0) {
    k = g->ngenes++;
    g->gene_ids = xrealloc(g->gene_ids, sizeof(char *) * g->ngenes);
    g->gene_names = xrealloc(g->gene_names, sizeof(char *) * g->ngenes);
    g->gene_types = xrealloc(g->gene_types, sizeof(char *) * g->ngenes);
    g->gene_ids[k] = strdup(key);
    g->gene_names[k] = NULL;
    g->gene_types[k] = NULL;
    strmap_put(&g->genemap, key, k);
  }
  free(g->gene_names[k]);
  free(g->gene_types[k]);
  g->gene_names[k] = strdup(name);
  g->gene_types[k] = strdup(type);
  return k;
}

static void set_str(char **dst, const char *v) {
  free(*dst);
  *dst = strdup(v);
}

// annotatePeaks.pl lines 3799-3838, in GTF order rather than Perl hash
// order. Keeps HOMER's bug of replacing the gene's %gene entry when the
// accession is not yet a key (see NOTES.md).
static void build_gene_table(gtfdata_t *g) {
  for (int r = 0; r < g->nann; r++) {
    struct annrec_s *a = &g->ann[r];
    const char *name = a->v[2] ? a->v[2] : "";
    const char *type = a->v[3] ? a->v[3] : "";
    if (!type[0] && a->v[4]) type = a->v[4];
    if (!type[0] && a->v[5]) type = a->v[5];
    if (!type[0] && a->v[6]) type = a->v[6];
    char *tid = strip_version(a->v[0] ? a->v[0] : "");
    char *gid = strip_version(a->v[1] ? a->v[1] : "");
    char *id = strip_version(a->id);
    if (gid[0]) {
      int gk = strmap_get(&g->genemap, gid);
      if (gk < 0) gk = gene_new(g, gid, name, "NA");
      strmap_put(&g->acc, id, gk);
      if (name[0]) set_str(&g->gene_names[gk], name);
      if (type[0]) set_str(&g->gene_types[gk], type);
    }
    if (strmap_get(&g->genemap, id) < 0) {
      // HOMER writes this entry under $gid instead of $id, wiping the gene's
      // name and type.
      if (!fixed(FIX_GENES)) gene_new(g, gid, name, type);
      gene_new(g, id, "", "NA");
    }
    int ik = strmap_get(&g->genemap, id);
    if (name[0]) set_str(&g->gene_names[ik], name);
    if (type[0]) set_str(&g->gene_types[ik], type);
    free(tid);
    free(gid);
    free(id);
  }
}

// getline() for a gzFile (zlib reads plain files as they are).
static long gz_getline(char **line, size_t *cap, gzFile gz) {
  size_t len = 0;
  if (*cap < 256) {
    *cap = 256;
    *line = xrealloc(*line, *cap);
  }
  for (;;) {
    if (gzgets(gz, *line + len, (int)(*cap - len)) == NULL) break;
    len += strlen(*line + len);
    if (len > 0 && (*line)[len - 1] == '\n') break;
    if (len + 1 < *cap) break;   // end of file without a newline
    *cap *= 2;
    *line = xrealloc(*line, *cap);
  }
  int err;
  gzerror(gz, &err);
  if (err != Z_OK && err != Z_STREAM_END) quit("Error reading the GTF file");
  return len > 0 ? (long)len : -1;
}

// parseGTF.pl with the defaults findcsRNATSS.pl and annotatePeaks.pl use
static void parse_gtf(const char *path, gtfdata_t *out) {
  memset(out, 0, sizeof(*out));
  strmap_init(&out->acc, 1024);
  strmap_init(&out->genemap, 1024);
  strmap_init(&out->annmap, 1024);
  FILE *fp = fopen(path, "r");
  if (fp == NULL) quit("Could not open \"%s\"", path);
  unsigned char magic[2] = {0, 0};
  if (fread(magic, 1, 2, fp) == 2 && magic[0] == 0x1f && magic[1] == 0x8b &&
      !fixed(FIX_GTFGZ)) {
    quit("%s is gzip-compressed; HOMER's parseGTF.pl reads it with a plain "
        "open() and finds no features, so decompress it first", path);
  }
  fclose(fp);
  gzFile gz = gzopen(path, "rb");
  if (gz == NULL) quit("Could not open \"%s\"", path);
  gtfline_t *gl = NULL;
  long ngl = 0, capgl = 0;
  char *attbuf = NULL, *attbuf2 = NULL;
  size_t attcap = 0;
  char *line = NULL;
  size_t cap = 0;
  ssize_t got;
  char *f[64];
  char *att[256];
  char *pair[16];
  while ((got = gz_getline(&line, &cap, gz)) != -1) {
    if (got > 0 && line[got - 1] == '\n') line[--got] = '\0';
    char *w = line;
    for (char *r = line; *r; r++) if (*r != '\r') *w++ = *r;
    *w = '\0';
    if (line[0] == '#') continue;
    if (strncmp(line, "track", 5) == 0 || strncmp(line, "browser", 7) == 0) continue;
    int nf = perl_split(line, '\t', f, 64);
    if (nf < 9) continue;
    int is_exon = strcmp(f[2], "exon") == 0;
    {
      // The anntable has one record per transcript_id over all features,
      // each attribute keeping its last value.
      size_t alen = strlen(f[8]) + 1;
      if (alen > attcap) {
        attcap = alen * 2;
        attbuf = xrealloc(attbuf, attcap);
        attbuf2 = xrealloc(attbuf2, attcap);
      }
      memcpy(attbuf, f[8], alen);
      char *copy = attbuf;
      char *at[256], *pr[16];
      int na2 = perl_split(copy, ';', at, 256);
      const char *tidv = NULL;
      for (int k = 0; k < na2; k++) {
        char *a = at[k];
        while (*a == ' ' || *a == '\t' || *a == '\n' || *a == '\r' || *a == '\f') a++;
        if (strncmp(a, "transcript_id", 13) != 0) continue;
        size_t l2 = strlen(a) + 1;
        memcpy(attbuf2, a, l2);
        int np = perl_split(attbuf2, ' ', pr, 16);
        if (np >= 2 && strcmp(pr[0], "transcript_id") == 0) {
          char *v = pr[1], *o2 = pr[1];
          for (; *v; v++) if (*v != '"') *o2++ = *v;
          *o2 = '\0';
          tidv = pr[1];
        }
      }
      int rec = ann_record(out, tidv ? tidv : "");
      for (int k = 0; k < na2; k++) {
        char *a = at[k];
        while (*a == ' ' || *a == '\t' || *a == '\n' || *a == '\r' || *a == '\f') a++;
        int np = perl_split(a, ' ', pr, 16);
        if (np < 2) continue;
        char *v = pr[1], *o2 = pr[1];
        for (; *v; v++) if (*v != '"') *o2++ = *v;
        *o2 = '\0';
        for (int x = 0; x < ANN_NATT; x++) {
          if (strcmp(pr[0], ann_att[x]) == 0) {
            if (out->ann[rec].v[x] == NULL || strcmp(out->ann[rec].v[x], pr[1]) != 0) {
              free(out->ann[rec].v[x]);
              out->ann[rec].v[x] = strdup(pr[1]);
            }
          }
        }
      }
    }
    if (!is_exon) continue;
    char d = f[6][0];
    if (strcmp(f[6], ".") == 0) d = '+';
    if (strcmp(f[6], "+") != 0 && strcmp(f[6], "-") != 0 && strcmp(f[6], ".") != 0) {
      quit("Unsupported strand \"%s\" in %s", f[6], path);
    }
    char *gid = "", *tid = "";
    int na = perl_split(f[8], ';', att, 256);
    for (int k = 0; k < na; k++) {
      char *a = att[k];
      while (*a == ' ' || *a == '\t' || *a == '\n' || *a == '\r' || *a == '\f') a++;
      int np = perl_split(a, ' ', pair, 16);
      if (np < 2) continue;
      char *v = pair[1], *o = pair[1];
      for (; *v; v++) if (*v != '"') *o++ = *v;
      *o = '\0';
      if (strcmp(pair[0], "gene_id") == 0) gid = pair[1];
      else if (strcmp(pair[0], "transcript_id") == 0) tid = pair[1];
    }
    if (gid[0] != '\0' && tid[0] == '\0') tid = gid;
    if (gid[0] == '\0' && tid[0] != '\0') gid = tid;
    if (ngl == capgl) {
      capgl = capgl ? capgl * 2 : 65536;
      gl = xrealloc(gl, sizeof(gtfline_t) * capgl);
    }
    gtfline_t *x = &gl[ngl];
    x->g = arena_strdup(gid);
    x->t = arena_strdup(tid);
    x->chr = chr_id(f[0]);
    x->s = (long)perl_num(f[3]);
    x->e = (long)perl_num(f[4]);
    x->d = d;
    x->idx = ngl;
    ngl++;
  }
  free(line);
  free(attbuf);
  free(attbuf2);
  gzclose(gz);
  debug_mark("gtf read");
  build_gene_table(out);
  debug_mark("gene table");
  if (ngl > 1) qsort(gl, ngl, sizeof(gtfline_t), cmp_gtfline);

  // parseGTF.pl's main loop: a transcript ID reappearing in a new block
  // renames the earlier one to <id>-HOMER<n>, and lines on the same
  // chromosome but the other strand are skipped.
  strmap_t genes, gnames;
  strmap_init(&genes, 1024);
  strmap_init(&gnames, 1024);
  gene_t *gv = NULL;
  int ngv = 0, capgv = 0;
  char *curr = strdup("");
  for (long i = 0; i < ngl; i++) {
    gtfline_t *x = &gl[i];
    const char *id = x->t;
    int gi = strmap_get(&genes, id);
    if (gi >= 0 && gv[gi].chr == x->chr && gv[gi].d != x->d) continue;
    if (strcmp(curr, id) != 0) {
      if (gi >= 0) {
        int cnt = strmap_get(&gnames, id) + 1;
        strmap_put(&gnames, id, cnt);
        size_t len = strlen(id) + 32;
        char *nid = xmalloc(len);
        snprintf(nid, len, "%s-HOMER%d", id, cnt);
        strmap_put(&genes, nid, gi);
        free(nid);
      } else {
        strmap_put(&gnames, id, 1);
      }
      if (ngv == capgv) {
        capgv = capgv ? capgv * 2 : 4096;
        gv = xrealloc(gv, sizeof(gene_t) * capgv);
      }
      gene_t *g = &gv[ngv];
      g->chr = x->chr;
      g->d = x->d;
      g->s = x->s;
      g->e = x->e;
      g->ex = NULL;
      g->n = g->cap = 0;
      strmap_put(&genes, id, ngv);
      gi = ngv++;
    }
    gene_t *g = &gv[gi];
    if (g->s > x->s) g->s = x->s;
    if (g->e < x->e) g->e = x->e;
    if (g->n == g->cap) {
      g->cap = g->cap ? g->cap * 2 : 8;
      g->ex = xrealloc(g->ex, sizeof(long) * 2 * g->cap);
    }
    g->ex[2 * g->n] = x->s;
    g->ex[2 * g->n + 1] = x->e;
    g->n++;
    free(curr);
    curr = strdup(id);
  }
  free(curr);

  debug_mark("transcripts");
  // @geneKeys
  genekey_t *keys = xmalloc(sizeof(genekey_t) * (genes.n ? genes.n : 1));
  int nk = 0;
  for (size_t i = 0; i < genes.cap; i++) {
    if (!genes.keys[i]) continue;
    keys[nk].id = genes.keys[i];
    keys[nk].gene = genes.vals[i];
    nk++;
  }
  qsort(keys, nk, sizeof(genekey_t), cmp_genekey);

  // parseGTF.pl tss mode
  for (int k = 0; k < nk; k++) {
    gene_t *g = &gv[keys[k].gene];
    long tss = g->d == '-' ? g->e : g->s;
    regv_add(&out->tss, arena_strdup(keys[k].id), g->chr, tss - PARSEGTF_BUFFER,
        tss + PARSEGTF_BUFFER, g->d == '-' ? 1 : 0);
  }
  // parseGTF.pl exons mode, with names made unique by checkName
  strmap_t names;
  strmap_init(&names, 4096);
  int capl = 0;
  out->cls = NULL;
  for (int k = 0; k < nk; k++) {
    gene_t *g = &gv[keys[k].gene];
    for (int i = 0; i < g->n; i++) {
      int N = g->d == '-' ? g->n - i : i + 1;
      size_t len = strlen(keys[k].id) + 64;
      char *name = xmalloc(len + 32);
      snprintf(name, len, "exon (%s, exon %d of %d)", keys[k].id, N, g->n);
      int c = strmap_get(&names, name);
      if (c >= 0) {
        c++;
        strmap_put(&names, name, c);
        size_t l = strlen(name);
        snprintf(name + l, 32, "-HOMER%d", c);
      } else {
        strmap_put(&names, name, 1);
      }
      long s = g->ex[2 * i], e = g->ex[2 * i + 1];
      regv_add(&out->exons, arena_strdup(name), g->chr, s, e, g->d == '-' ? 1 : 0);
      if (out->exons.n > capl) {
        capl = out->exons.cap;
        out->cls = xrealloc(out->cls, capl);
      }
      // findcsRNATSS.pl's egrep runs on the whole printed line.
      size_t ll = strlen(name) + strlen(chrnames[g->chr]) + 64;
      char *full = xmalloc(ll);
      snprintf(full, ll, "%s\t%s\t%ld\t%ld\t%c\tE", name, chrnames[g->chr], s, e, g->d);
      out->cls[out->exons.n - 1] = strstr(full, "exon 1 of 1)") ? 's' :
          strstr(full, "exon 1 of ") ? 'f' : 'o';
      free(full);
      free(name);
    }
  }
  strmap_free(&names);
  free(keys);
  for (int i = 0; i < ngv; i++) free(gv[i].ex);
  free(gv);
  strmap_free(&genes);
  strmap_free(&gnames);
  free(gl);
}

// adjustPeakFile.pl -----------------------------------------------------------

typedef struct {
  adjust_t size;
  int given;      // adjustPeakFile.pl -size given
  long move;
  int p5, p3, flip;
} adjopts_t;

// One adjustPeakFile.pl call, after bed2pos.pl -check has dropped regions
// starting before 0.
static void adjust(const regv_t *in, regv_t *out, const adjopts_t *o) {
  memset(out, 0, sizeof(*out));
  for (int i = 0; i < in->n; i++) {
    const reg_t *r = &in->r[i];
    if (!fixed(FIX_NEGSTART) && (r->s < 0 || r->e < 0)) continue;
    long s = r->s, e = r->e;
    int minus = r->strand == 1;
    if (o->p5) {
      long len = (long)floor((e - s) / 2.0);
      long p = minus ? e : s;
      s = p - len;
      e = p + len;
    }
    if (o->p3) {
      long len = (long)floor((e - s) / 2.0);
      long p = minus ? s : e;
      s = p - len;
      e = p + len;
    }
    if (minus) {
      s -= o->move;
      e -= o->move;
    } else {
      s += o->move;
      e += o->move;
    }
    if (!o->given) {
      adjust_t a = o->size;
      a.move = 0;
      adjust_region(&a, s, e, minus, &s, &e);
    }
    if (e < s) continue;
    char strand = r->strand;
    if (o->flip) strand = minus ? 0 : 1;
    regv_add(out, r->name, r->chr, s, e, strand)->focus = r->focus;
  }
}

static adjopts_t adj_size(const char *spec) {
  adjopts_t o;
  memset(&o, 0, sizeof(o));
  o.size = adjust_spec(spec, "-size");
  o.move = o.size.move;
  return o;
}

static adjopts_t adj_given(void) {
  adjopts_t o;
  memset(&o, 0, sizeof(o));
  o.given = 1;
  return o;
}

// bed2pos.pl -check -unique, as annotatePeaks.pl runs it on its input
static void bed2pos_unique(const regv_t *in, regv_t *out) {
  memset(out, 0, sizeof(*out));
  strmap_t names, dup;
  strmap_init(&names, in->n + 16);
  strmap_init(&dup, 64);
  for (int i = 0; i < in->n; i++) {
    const reg_t *r = &in->r[i];
    if (!fixed(FIX_NEGSTART) && (r->s < 0 || r->e < 0)) continue;
    if (strmap_get(&names, r->name) >= 0) {
      int c = strmap_get(&dup, r->name);
      c = c < 0 ? 2 : c + 1;
      strmap_put(&dup, r->name, c);
      size_t len = strlen(r->name) + 32;
      char *nn = xmalloc(len);
      snprintf(nn, len, "%s-%d", r->name, c);
      strmap_put(&names, nn, 1);
      regv_add(out, arena_strdup(nn), r->chr, r->s, r->e, r->strand)->focus = r->focus;
      free(nn);
    } else {
      strmap_put(&names, r->name, 1);
      regv_add(out, r->name, r->chr, r->s, r->e, r->strand)->focus = r->focus;
    }
  }
  strmap_free(&names);
  strmap_free(&dup);
}

// PeakLibrary::readPeakFile ---------------------------------------------------

typedef struct {
  tss_peak_t *pk;     // pid = index into the region vector
  tss_peak_t **arr;   // grouped by chromosome, each group in ChrPeaks order
  int n;
  int *first;         // group boundaries, nchrnames + 1 of them
  int nchr;
} plib_t;

static void plib_build(plib_t *L, const regv_t *v) {
  L->n = v->n;
  L->nchr = nchrnames;
  L->pk = xcalloc(v->n ? v->n : 1, sizeof(tss_peak_t));
  L->arr = xmalloc(sizeof(tss_peak_t *) * (v->n ? v->n : 1));
  L->first = xcalloc(nchrnames + 1, sizeof(int));
  for (int i = 0; i < v->n; i++) {
    tss_peak_t *p = &L->pk[i];
    const reg_t *r = &v->r[i];
    p->chr = r->chr;
    p->pid = i;
    p->start = (int)r->s;
    p->end = (int)r->e;
    p->tag_start = p->start;
    p->tag_end = p->end;
    p->ref_pos = (p->start + p->end) / 2;
    p->strand = r->strand;
    L->first[r->chr + 1]++;
  }
  for (int c = 0; c < nchrnames; c++) L->first[c + 1] += L->first[c];
  int *fill = xmalloc(sizeof(int) * (nchrnames ? nchrnames : 1));
  for (int c = 0; c < nchrnames; c++) fill[c] = L->first[c];
  for (int i = 0; i < v->n; i++) L->arr[fill[L->pk[i].chr]++] = &L->pk[i];
  free(fill);
  for (int c = 0; c < nchrnames; c++) {
    tss_sort_chr(L->arr + L->first[c], L->first[c + 1] - L->first[c]);
  }
}

static void plib_free(plib_t *L) {
  free(L->pk);
  free(L->arr);
  free(L->first);
}

static int tagdir_find(const tagdir_t *td, const char *chr) {
  for (int k = 0; k < td->nchr; k++) {
    if (strcmp(td->chr[k], chr) == 0) return k;
  }
  return -1;
}

// mergePeaks -strand -cobound 1 (PeakLibrary::getCoBoundPeaks). hit[k][i]
// is the first region of set k overlapping reference peak i, or -1. With
// maxdist the peaks are resized without re-sorting, so the scan in
// ChrPeaks::getOverlappingPeaks can miss overlaps, as HOMER's does (see
// NOTES.md).
static void cobound(plib_t *ref, plib_t **sets, int nsets, int maxdist,
    int **hit) {
  if (maxdist > 0) {
    int half = maxdist / 2;
    plib_t *all[16];
    all[0] = ref;
    for (int k = 0; k < nsets; k++) all[k + 1] = sets[k];
    for (int k = 0; k <= nsets; k++) {
      for (int i = 0; i < all[k]->n; i++) {
        tss_peak_t *p = &all[k]->pk[i];
        int mid = (p->start + p->end) / 2;
        p->start = mid - half;
        p->end = mid + half;
      }
      // HOMER scans the arrays in their old order, which no longer sorts
      // them by start, and misses overlaps; sorting again finds them all.
      if (fixed(FIX_COBOUND)) {
        plib_t *L = all[k];
        for (int i = 0; i < L->n; i++) {
          L->pk[i].tag_start = L->pk[i].start;
          L->pk[i].tag_end = L->pk[i].end;
        }
        for (int c = 0; c < L->nchr; c++) {
          tss_sort_chr(L->arr + L->first[c], L->first[c + 1] - L->first[c]);
        }
      }
    }
  }
  const int safe = 1;
  tss_peak_t **list = NULL;
  int nlist = 0, caplist = 0;
  for (int k = 0; k < nsets; k++) {
    for (int i = 0; i < ref->n; i++) hit[k][i] = -1;
    plib_t *S = sets[k];
    for (int c = 0; c < ref->nchr && c < S->nchr; c++) {
      tss_peak_t **P = ref->arr + ref->first[c];
      int np = ref->first[c + 1] - ref->first[c];
      tss_peak_t **Q = S->arr + S->first[c];
      int nq = S->first[c + 1] - S->first[c];
      if (np == 0 || nq == 0) continue;
      int si = 0;
      for (int i = 0; i < np; i++) {
        while (si < nq && Q[si]->end + safe < P[i]->start) si++;
        if (si == nq) break;
        nlist = 0;
        for (int j = si; j < nq; j++) {
          if (Q[j]->start - safe > P[i]->end) break;
          if (P[i]->strand != Q[j]->strand) continue;
          int add = 0;
          if (Q[j]->start >= P[i]->start && Q[j]->start <= P[i]->end) {
            add = 1;
          } else if (Q[j]->end >= P[i]->start && Q[j]->end <= P[i]->end) {
            add = 1;
          } else if (Q[j]->start <= P[i]->start && Q[j]->end >= P[i]->end) {
            add = 1;
          }
          if (add) {
            if (nlist == caplist) {
              caplist = caplist ? caplist * 2 : 64;
              list = xrealloc(list, sizeof(tss_peak_t *) * caplist);
            }
            list[nlist++] = Q[j];
          }
        }
        // PeakMapping::calculateCoverage, whose qsort decides which of
        // several identical regions is named first
        if (nlist > 0) {
          tss_sort_chr(list, nlist);
          hit[k][P[i]->pid] = list[0]->pid;
        }
      }
    }
  }
  free(list);
}

static long *sort_keys;

static int cmp_key_idx(const void *a, const void *b) {
  long x = sort_keys[*(const int *)a], y = sort_keys[*(const int *)b];
  return x < y ? -1 : x > y;
}

// sortPeakNames with all values tied
static int cmp_print(const void *a, const void *b) {
  const tss_peak_t *p1 = *(tss_peak_t *const *)a, *p2 = *(tss_peak_t *const *)b;
  int c = homer_chrcmp(chrnames[p1->chr], chrnames[p2->chr]);
  if (c) return c;
  if (p1->start > p2->start) return 1;
  if (p1->start < p2->start) return -1;
  if (fixed(FIX_TIES)) {
    if (p1->strand != p2->strand) return p1->strand < p2->strand ? -1 : 1;
    if (p1->end != p2->end) return p1->end < p2->end ? -1 : 1;
    if (p1->pid != p2->pid) return p1->pid < p2->pid ? -1 : 1;
  }
  return 0;
}

// Runs fn on each chromosome of one or more region libraries in parallel,
// with that chromosome's tags from td, loaded once for all of them (ct is
// NULL if td lacks the chromosome). Each call changes only its own
// chromosome's regions.
typedef void (*lib_fn_t)(tss_peak_t **arr, int m, const chrtags_t *ct,
    void *data);

typedef struct {
  plib_t **L;
  int nl;
  const tagdir_t *td;
  lib_fn_t fn;
  void **data;
  chrtags_t *ct;      // one per thread
} lib_job_t;

static void lib_chr(void *arg, int c, int worker) {
  lib_job_t *j = arg;
  const chrtags_t *ct = NULL;
  int loaded = 0;
  for (int l = 0; l < j->nl; l++) {
    tss_peak_t **arr = j->L[l]->arr + j->L[l]->first[c];
    int m = j->L[l]->first[c + 1] - j->L[l]->first[c];
    if (m == 0) continue;
    if (!loaded) {
      loaded = 1;
      int k = tagdir_find(j->td, chrnames[c]);
      if (k >= 0) {
        tagdir_load_chr(j->td, k, &j->ct[worker]);
        ct = &j->ct[worker];
      }
    }
    j->fn(arr, m, ct, j->data[l]);
  }
}

static void libs_for_chr(plib_t **L, int nl, const tagdir_t *td, lib_fn_t fn,
    void **data) {
  int nchr = L[0]->nchr;
  int nw = pool_workers(nchr);
  lib_job_t j = {L, nl, td, fn, data, xcalloc(nw, sizeof(chrtags_t))};
  long *weight = xcalloc(nchr ? nchr : 1, sizeof(long));
  for (int l = 0; l < nl; l++) {
    for (int c = 0; c < nchr; c++) weight[c] += L[l]->first[c + 1] - L[l]->first[c];
  }
  int *order = pool_order(weight, nchr);
  pool_for(nchr, order, lib_chr, &j);
  for (int w = 0; w < nw; w++) chrtags_free(&j.ct[w]);
  free(j.ct);
  free(weight);
  free(order);
}

static void lib_for_chr(plib_t *L, const tagdir_t *td, lib_fn_t fn, void *data) {
  libs_for_chr(&L, 1, td, fn, &data);
}

static void center_chr(tss_peak_t **arr, int m, const chrtags_t *ct,
    void *data) {
  (void)data;
  const int half = 200, frag = 1;
  tss_set_tag_size_ref_pos(arr, m, -half - frag, half + frag);
  for (int i = 0; i < m; i++) arr[i]->nrtags = 0;
  if (ct != NULL) tss_add_tag_library(arr, m, ct);
  for (int i = 0; i < m; i++) tss_center_peak(arr[i], frag);
  tss_free_peak_tags(arr, m);
  if (ct != NULL) {
    int maxp = (int)ct->apparent_size;
    for (int i = 0; i < m; i++) {
      tss_peak_t *p = arr[i];
      if (p->start < 1) p->start = 1;
      if (p->end < 1) p->end = 1;
      if (p->start > maxp) p->start = maxp;
      if (p->end > maxp) p->end = maxp;
    }
  }
}

// getPeakTags -center -fragLength 1 -start -200 -end 200 -strand +
// -tagAdjust 0, returning the regions in PeakLibrary::print order, which
// later steps depend on.
static void center_regions(const regv_t *in, const tagdir_t *td, regv_t *out) {
  plib_t L;
  plib_build(&L, in);
  lib_for_chr(&L, td, center_chr, NULL);

  // Hashtable keys (hash % (lines + 1000), then insertion order) sorted by
  // sortPeakNames; the value column is "E", so all values tie.
  int n = L.n;
  unsigned int size = (unsigned int)n + 1000;
  long *key = xmalloc(sizeof(long) * (n ? n : 1));
  tss_peak_t **ord = xmalloc(sizeof(tss_peak_t *) * (n ? n : 1));
  for (int i = 0; i < n; i++) {
    unsigned int b = homer_hash(in->r[i].name) % size;
    key[i] = (long)b * ((long)n + 1) + i;
  }
  int *idx = xmalloc(sizeof(int) * (n ? n : 1));
  for (int i = 0; i < n; i++) idx[i] = i;
  sort_keys = key;
  if (n > 1) qsort(idx, n, sizeof(int), cmp_key_idx);
  for (int i = 0; i < n; i++) ord[i] = &L.pk[idx[i]];
  if (n > 1) qsort(ord, n, sizeof(tss_peak_t *), cmp_print);
  memset(out, 0, sizeof(*out));
  for (int i = 0; i < n; i++) {
    const tss_peak_t *p = ord[i];
    const reg_t *r = &in->r[p->pid];
    reg_t *o = regv_add(out, r->name, r->chr, p->start, p->end, p->strand);
    o->focus = p->focus_ratio;
  }
  free(idx);
  free(ord);
  free(key);
  plib_free(&L);
}

typedef struct {
  double *out;
  int mode;
} count_job_t;

static void count_chr(tss_peak_t **arr, int m, const chrtags_t *ct,
    void *data) {
  count_job_t *j = data;
  // The two setPeakTagSize sorts after the one in plib_build()
  tss_sort_chr(arr, m);
  tss_sort_chr(arr, m);
  if (ct == NULL) return;
  tss_count_tags_strand(arr, m, ct, j->mode);
  for (int i = 0; i < m; i++) j->out[arr[i]->pid] = arr[i]->cnt;
}

// getPeakTags counts, as in quantify() in callcs.c, over 150 bp around the
// centre (annotatePeaks.pl -size 150) or the whole region (-size given), for
// several region sets at once (nv of them, sharing each chromosome's tags)
static void count_regions_n(const regv_t *const *v, int nv, const tagdir_t *td,
    const int *given, int mode, double **out) {
  plib_t *L = xmalloc(sizeof(plib_t) * nv);
  plib_t **Lp = xmalloc(sizeof(plib_t *) * nv);
  count_job_t *j = xmalloc(sizeof(count_job_t) * nv);
  void **data = xmalloc(sizeof(void *) * nv);
  for (int k = 0; k < nv; k++) {
    plib_build(&L[k], v[k]);
    for (int i = 0; i < L[k].n; i++) {
      tss_peak_t *p = &L[k].pk[i];
      if (!given[k]) {
        p->tag_start = p->ref_pos - 75;
        p->tag_end = p->ref_pos + 75;
      }
      out[k][i] = 0.0;
    }
    Lp[k] = &L[k];
    j[k] = (count_job_t){out[k], mode};
    data[k] = &j[k];
  }
  libs_for_chr(Lp, nv, td, count_chr, data);
  for (int k = 0; k < nv; k++) plib_free(&L[k]);
  free(L);
  free(Lp);
  free(j);
  free(data);
}

static void count_regions(const regv_t *v, const tagdir_t *td, int given,
    int mode, double *out) {
  count_regions_n(&v, 1, td, &given, mode, &out);
}

// Statistics.pm ---------------------------------------------------------------

// Perl evaluates every operation separately, so no contraction here.
#pragma clang fp contract(off)
#pragma STDC FP_CONTRACT OFF

static double perl_gammln(double xx) {
  static const double cof[6] = {76.18009172947146, -86.50532032941677,
    24.01409824083091, -1.231739572450155,
    0.1208650973866179e-2, -0.5396239384953e-5};
  double x, y, tmp, ser;
  y = xx;
  x = xx;
  tmp = x + 5.5;
  double t2 = (x + 0.5) * log(tmp);
  tmp -= t2;
  ser = 1.000000000190015;
  for (int j = 0; j <= 5; j++) {
    y += 1;
    ser += cof[j] / y;
  }
  double a = -1 * tmp;
  return a + log(2.5066282746310005 * ser / x);
}

static double perl_factln(long n) {
  if (n <= 1) return 0;
  return perl_gammln((double)n + 1);
}

static double bicoln(long nn, long k) {
  double a = perl_factln(nn) - perl_factln(k);
  return a - perl_factln(nn - k);
}

static double loghypergeo(long N, long n1, long n2, long n) {
  double c3 = bicoln(N, n2);
  double P = 0;
  long AA = n1 > n2 ? n2 : n1;
  for (long i = n; i <= AA; i++) {
    double c1 = bicoln(n1, i);
    double c2 = bicoln(N - n1, n2 - i);
    double p = (c1 + c2) - c3;
    if (i == n) {
      P = p;
    } else {
      P += log(1 + exp(p - P));
    }
  }
  return P;
}

#pragma clang fp contract(on)

static int cmp_desc(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return x < y ? 1 : x > y ? -1 : 0;
}

// annotateRelativePosition.pl -------------------------------------------------

typedef struct {
  long p;
  char d;
  const char *id;
} target_t;

static int cmp_target(const void *a, const void *b) {
  const target_t *x = a, *y = b;
  if (x->p != y->p) return x->p < y->p ? -1 : 1;
  return strcmp(x->id, y->id);
}

// Main ------------------------------------------------------------------------

static const char *first_overlap(const regv_t *v, int idx, char *buf, size_t n) {
  // split /,/, then s/^.*?\(// and s/\)$// on the first element
  if (idx < 0) {
    buf[0] = '\0';
    return buf;
  }
  const char *name = v->r[idx].name;
  size_t len = strcspn(name, ",");
  char *tmp = strndup(name, len);
  char *p = strchr(tmp, '(');
  const char *q = p ? p + 1 : tmp;
  snprintf(buf, n, "%s", q);
  size_t l = strlen(buf);
  if (l > 0 && buf[l - 1] == ')') buf[l - 1] = '\0';
  free(tmp);
  return buf;
}

static char *junc_id(const char *name) {
  if (strncmp(name, "exon (", 6) != 0 && strncmp(name, "non-coding (", 12) != 0) {
    return NULL;
  }
  const char *a = strchr(name, '(') + 1;
  const char *b = strstr(a, ", exon 1 of");
  if (b == NULL) return NULL;
  return strndup(a, b - a);
}

typedef struct {
  const regv_t *regs;
  strmap_t map;   // transcript ID -> index into seqs
  char **seqs;
  int n;
} junc_t;

// A later sequence for the same transcript replaces an earlier one.
static void junc_add(void *data, const seq_region_t *r, const char *seq) {
  junc_t *j = data;
  char *id = junc_id(j->regs->r[r->id].name);
  if (id == NULL) return;
  int k = strmap_get(&j->map, id);
  if (k < 0) {
    k = j->n++;
    j->seqs = xrealloc(j->seqs, sizeof(char *) * j->n);
    j->seqs[k] = NULL;
    strmap_put(&j->map, id, k);
  }
  free(j->seqs[k]);
  j->seqs[k] = strdup(seq);
  free(id);
}

// The threshold with the largest TSS-minus-exon CDF difference, or the
// smallest hypergeometric p-value with -fisherExact, written to
// <prefix>.inputDistribution.txt or .rnaDistribution.txt (lines 725-866).
// The RNA-seq loop counts an exon fold equal to a TSS fold as above it and
// the input loop does not.
static void cdf_threshold(double *tss, int nx, double *ex, int ny, int rna,
    const annot_opts_t *o, const char *what, double *thresh_out,
    double *diff_out) {
  qsort(tss, nx, sizeof(double), cmp_desc);
  qsort(ex, ny, sizeof(double), cmp_desc);
  size_t plen = strlen(o->prefix) + 32;
  char *path = xmalloc(plen);
  snprintf(path, plen, "%s.%sDistribution.txt%s", o->prefix, what, o->gz ? ".gz" : "");
  ofile_t *of = ofile_open(path, o->gz);
  FILE *fd = ofile_fp(of);
  fprintf(fd, "%s log2 ratio\tTSS CDF\tExon CDF\tDifference\tHGpvalue\n",
      rna ? "csRNA/RNA" : "csRNA/input");
  int j = 0;
  double maxdiff = -1, minp = 1, thresh = 0;
  long N = nx + ny;
  char b1[40], b2[40], b3[40], b4[40], b5[40];
  for (int i = 0; i < nx; i++) {
    if (i + 1 < nx && tss[i] - tss[i + 1] < EPS) continue;
    while (j < ny && (rna ? ex[j] + EPS >= tss[i] : ex[j] + EPS > tss[i])) j++;
    double fx = (double)(i + 1) / nx;
    double fy = (double)j / ny;
    double diff = fx - fy;
    if (o->fisher) {
      double p = loghypergeo(N, nx, i + 1 + j, i + 1);
      if (p < minp) {
        minp = p;
        thresh = tss[i];
      }
      perl_fmt(p, b5, sizeof(b5));
    } else {
      if (diff > maxdiff) {
        maxdiff = diff;
        thresh = tss[i];
      }
      snprintf(b5, sizeof(b5), "NA");
    }
    fprintf(fd, "%s\t%s\t%s\t%s\t%s\n", perl_fmt(tss[i], b1, sizeof(b1)),
        perl_fmt(fx, b2, sizeof(b2)), perl_fmt(fy, b3, sizeof(b3)),
        perl_fmt(diff, b4, sizeof(b4)), b5);
  }
  ofile_close(of, NULL, NULL);
  free(path);
  fprintf(stderr, "\n\tMaxDiff(%s) = %s\n", what, perl_fmt(maxdiff, b1, sizeof(b1)));
  if (o->fisher) {
    fprintf(stderr, "\n\t%s(%s) = %s\n", rna ? "MinPvalue" : "MinP", what,
        perl_fmt(minp, b1, sizeof(b1)));
  }
  fprintf(stderr, "\tThreshold(%s) = %s\n\n", what, perl_fmt(thresh, b1, sizeof(b1)));
  if (maxdiff < o->min_dist_diff) {
    fprintf(stderr, "\tDifference in distributions is very small - be careful! (vs. %s)\n", what);
  }
  *thresh_out = thresh;
  *diff_out = o->fisher ? minp : maxdiff;
}

// Set CSRNATSS_DEBUG_DIR to dump intermediate region sets as peak files.
static void debug_dump(const char *tag, const regv_t *v) {
  const char *dir = getenv("CSRNATSS_DEBUG_DIR");
  if (dir == NULL) return;
  char path[4096];
  snprintf(path, sizeof(path), "%s/%s.txt", dir, tag);
  FILE *fp = fopen(path, "w");
  if (fp == NULL) return;
  for (int i = 0; i < v->n; i++) {
    const reg_t *r = &v->r[i];
    fprintf(fp, "%s\t%s\t%ld\t%ld\t%c\t%.3f\n", r->name, chrnames[r->chr], r->s,
        r->e, r->strand == 1 ? '-' : '+', r->focus);
  }
  fclose(fp);
}

void annot_run(const annot_opts_t *o, const tss_result_t *res,
    const tagdir_t *td, annot_result_t *out) {
  int n = res->npeaks;
  memset(out, 0, sizeof(*out));
  out->rows = xcalloc(n ? n : 1, sizeof(annot_row_t));
  strmap_init(&chrmap, 256);
  // As annotatePeaks.pl prints it; log checks downstream look for this line.
  fprintf(stderr, "\tCustom annotation GTF file: %s (using transcript_id)\n", o->gtf);

  regv_t clusters;
  memset(&clusters, 0, sizeof(clusters));
  char name[256];
  for (int i = 0; i < n; i++) {
    const tss_peak_t *p = &res->peaks[i];
    snprintf(name, sizeof(name), "%s-%d", td->chr[p->chr], p->pid);
    regv_add(&clusters, arena_strdup(name), chr_id(td->chr[p->chr]), p->start, p->end,
        p->strand == 1 ? 1 : 0);
  }

  debug_mark("annotation start");
  gtfdata_t g;
  parse_gtf(o->gtf, &g);
  debug_mark("parsed gtf");

  // findcsRNATSS.pl lines 378-454
  regv_t gtftss, tmp, anti, single, firstex, other, tp, fp, diverg;
  adjopts_t a400 = adj_size(GTF_TSS_SIZE);
  adjust(&g.tss, &gtftss, &a400);
  adjopts_t aflip = adj_given();
  aflip.flip = 1;
  adjust(&gtftss, &tmp, &aflip);
  adjopts_t a600 = adj_size("600");
  adjust(&tmp, &anti, &a600);
  regv_free(&tmp);
  memset(&single, 0, sizeof(single));
  memset(&firstex, 0, sizeof(firstex));
  memset(&other, 0, sizeof(other));
  for (int i = 0; i < g.exons.n; i++) {
    const reg_t *r = &g.exons.r[i];
    regv_t *dst;
    if (g.cls[i] == 's') dst = &single;
    else if (g.cls[i] == 'f') dst = &firstex;
    else dst = &other;
    regv_add(dst, r->name, r->chr, r->s, r->e, r->strand);
  }
  adjopts_t a5 = adj_size(GTF_TSS_SIZE);
  a5.p5 = 1;
  adjust(&firstex, &tp, &a5);
  memset(&fp, 0, sizeof(fp));
  regv_append(&fp, &other);
  if (o->include_single) {
    adjust(&single, &tmp, &a5);
    regv_append(&tp, &tmp);
    regv_free(&tmp);
    regv_append(&fp, &single);
  }
  adjust(&clusters, &tmp, &aflip);
  adjopts_t adiv = adj_size("600");
  adiv.move = 200;
  adjust(&tmp, &diverg, &adiv);
  regv_free(&tmp);

  // Splice donors: adjustPeakFile.pl -3p -size -2,6 and homerTools extract
  junc_t junc;
  memset(&junc, 0, sizeof(junc));
  strmap_init(&junc.map, 1024);
  regv_t donors;
  adjopts_t a3 = adj_size("-2,6");
  a3.p3 = 1;
  adjust(&firstex, &donors, &a3);
  junc.regs = &donors;
  if (o->fasta != NULL) {
    seq_region_t *sr = xmalloc(sizeof(seq_region_t) * (donors.n ? donors.n : 1));
    for (int i = 0; i < donors.n; i++) {
      sr[i].chr = chrnames[donors.r[i].chr];
      sr[i].start = (int)donors.r[i].s;
      sr[i].end = (int)donors.r[i].e;
      sr[i].strand = donors.r[i].strand;
      sr[i].id = i;
    }
    seqfreq_extract(o->fasta, sr, donors.n, junc_add, &junc);
    free(sr);
  }
  int *jpos = xmalloc(sizeof(int) * (junc.n ? junc.n : 1));
  char *jdir = xcalloc(junc.n ? junc.n : 1, 1);
  int *jset = xcalloc(junc.n ? junc.n : 1, sizeof(int));
  for (int i = 0; i < firstex.n; i++) {
    char *id = junc_id(firstex.r[i].name);
    if (id == NULL) continue;
    int k = strmap_get(&junc.map, id);
    free(id);
    if (k < 0) continue;
    jpos[k] = (int)(firstex.r[i].strand == 1 ? firstex.r[i].s : firstex.r[i].e);
    jdir[k] = firstex.r[i].strand;
    jset[k] = 1;
  }

  // findcsRNATSS.pl lines 478-542
  {
    regv_t *sv[6] = {&gtftss, &single, &firstex, &other, &diverg, &anti};
    plib_t ref, sets[6];
    plib_t *sp[6];
    int *hit[6];
    plib_build(&ref, &clusters);
    for (int k = 0; k < 6; k++) {
      plib_build(&sets[k], sv[k]);
      sp[k] = &sets[k];
      hit[k] = xmalloc(sizeof(int) * (n ? n : 1));
    }
    cobound(&ref, sp, 6, -1, hit);
    char ov[6][512];
    for (int i = 0; i < n; i++) {
      annot_row_t *row = &out->rows[i];
      int any = 0;
      for (int k = 0; k < 6; k++) {
        first_overlap(sv[k], hit[k][i], ov[k], sizeof(ov[k]));
        if (hit[k][i] >= 0) any = 1;
      }
      row->dist2donor = strdup("");
      row->donor = strdup("");
      if (!any) {
        row->ann = "other";
        row->anngene = strdup("na");
        continue;
      }
      const char *gene = "";
      if (ov[1][0]) {
        row->ann = "singleExon";
        gene = ov[1];
      } else if (ov[0][0]) {
        row->ann = "tss";
        gene = ov[0];
        int k = strmap_get(&junc.map, gene);
        if (k >= 0) {
          free(row->donor);
          row->donor = strdup(junc.seqs[k]);
          if (jset[k]) {
            long tsspos = (long)floor((res->peaks[i].start + res->peaks[i].end) / 2.0);
            long d = jdir[k] == 1 ? tsspos - jpos[k] : jpos[k] - tsspos;
            char b[32];
            snprintf(b, sizeof(b), "%ld", d);
            free(row->dist2donor);
            row->dist2donor = strdup(b);
          }
        }
      } else if (ov[3][0]) {
        row->ann = ov[4][0] ? "otherExonBidirectional" : "otherExon";
        gene = ov[3];
      } else if (ov[2][0]) {
        row->ann = "firstExon";
        gene = ov[2];
      } else if (ov[5][0]) {
        row->ann = "tssAntisense";
        gene = ov[5];
      } else {
        row->ann = "other";
        gene = "";
      }
      row->anngene = strdup(gene);
    }
    plib_free(&ref);
    for (int k = 0; k < 6; k++) {
      plib_free(&sets[k]);
      free(hit[k]);
    }
  }

  debug_mark("annotation cobound");
  // Closest TSS, from annotatePeaks.pl -gtf via annotateRelativePosition.pl
  {
    int nt = g.tss.n;
    target_t *t = xmalloc(sizeof(target_t) * (nt ? nt : 1));
    int *first = xcalloc(nchrnames + 2, sizeof(int));
    for (int i = 0; i < nt; i++) first[g.tss.r[i].chr + 1]++;
    for (int c = 0; c < nchrnames; c++) first[c + 1] += first[c];
    int *fill = xmalloc(sizeof(int) * (nchrnames + 1));
    for (int c = 0; c < nchrnames; c++) fill[c] = first[c];
    for (int i = 0; i < nt; i++) {
      const reg_t *r = &g.tss.r[i];
      int k = fill[r->chr]++;
      t[k].p = r->strand == 1 ? r->e - PARSEGTF_BUFFER : r->s + PARSEGTF_BUFFER;
      t[k].d = r->strand;
      t[k].id = r->name;
    }
    free(fill);
    for (int c = 0; c < nchrnames; c++) {
      int m = first[c + 1] - first[c];
      if (m > 1) qsort(t + first[c], m, sizeof(target_t), cmp_target);
    }
    for (int i = 0; i < n; i++) {
      annot_row_t *row = &out->rows[i];
      int c = clusters.r[i].chr;
      int lo = c < nchrnames ? first[c] : 0, hi = c < nchrnames ? first[c + 1] : 0;
      if (hi <= lo) continue;
      long q = (long)floor((clusters.r[i].s + clusters.r[i].e) / 2.0);
      // last target before q, else the first one at or after q
      int a = lo, b = hi;
      while (a < b) {
        int mid = (a + b) / 2;
        if (t[mid].p < q) a = mid + 1; else b = mid;
      }
      int best;
      if (a > lo) {
        best = a - 1;
        if (a < hi && labs(t[a].p - q) < labs(q - t[best].p)) best = a;
      } else {
        best = lo;
      }
      row->has_dist = 1;
      row->dist = (t[best].p - q) * (t[best].d == 0 ? -1 : 1);
      char *tr = strdup(t[best].id);
      char *hp = strstr(tr, "-HOMER");
      if (hp) *hp = '\0';
      row->trans = tr;
      // annotatePeaks.pl tries the accession as is, then without its .N.
      int k = strmap_get(&g.acc, tr);
      if (k < 0) {
        size_t l = strlen(tr), i2 = l;
        while (i2 > 0 && tr[i2 - 1] >= '0' && tr[i2 - 1] <= '9') i2--;
        if (i2 < l && i2 > 0 && tr[i2 - 1] == '.') {
          char *alt = strndup(tr, i2 - 1);
          k = strmap_get(&g.acc, alt);
          free(alt);
        }
      }
      if (k >= 0) {
        // Columns 11, 15 and 18 of annotatePeaks.pl
        row->gene = strdup(g.gene_ids[k]);
        int gk = strmap_get(&g.genemap, g.gene_ids[k]);
        row->symbol = strdup(g.gene_names[gk] ? g.gene_names[gk] : "");
        row->type = strdup(g.gene_types[gk] ? g.gene_types[gk] : "");
      }
    }
    free(t);
    free(first);
  }

  regv_free(&gtftss);
  regv_free(&anti);
  regv_free(&diverg);
  regv_free(&other);
  regv_free(&g.exons);
  regv_free(&g.tss);
  free(g.cls);
  g.cls = NULL;

  // True and false positives, findcsRNATSS.pl lines 566-866
  if (o->in != NULL || o->rna != NULL) {
    regv_t tpc, fpc, fm;
    center_regions(&tp, o->cs, &tpc);
    center_regions(&fp, o->cs, &fpc);
    debug_mark("centered");
    regv_free(&tp);
    regv_free(&fp);
    adjopts_t am = adj_given();
    am.move = -150;
    am.flip = 1;
    regv_t thresh_clusters = clusters;
    if (o->nthresh > 0 && o->nthresh < thresh_clusters.n) thresh_clusters.n = o->nthresh;
    adjust(&thresh_clusters, &fm, &am);
    debug_dump("tpc", &tpc);
    debug_dump("fpc", &fpc);
    debug_dump("fm", &fm);
    // mergePeaks <fp> <tp> <tmp> -cobound 1 -strand -d 400
    plib_t ref, s1, s2;
    plib_build(&ref, &fpc);
    plib_build(&s1, &tpc);
    plib_build(&s2, &fm);
    plib_t *sp[2] = {&s1, &s2};
    int *hit[2];
    hit[0] = xmalloc(sizeof(int) * (fpc.n ? fpc.n : 1));
    hit[1] = xmalloc(sizeof(int) * (fpc.n ? fpc.n : 1));
    cobound(&ref, sp, 2, 400, hit);
    // %tpfpdata: one entry per name, a later TP replacing an FP
    strmap_t ids;
    strmap_init(&ids, tpc.n + fpc.n + 16);
    int nids = 0;
    char *istp = xcalloc(tpc.n + fpc.n + 1, 1);
    regv_t co0;
    memset(&co0, 0, sizeof(co0));
    for (int i = 0; i < fpc.n; i++) {
      if (hit[0][i] < 0 && hit[1][i] < 0) {
        if (strmap_get(&ids, fpc.r[i].name) < 0) strmap_put(&ids, fpc.r[i].name, nids++);
        regv_add(&co0, fpc.r[i].name, fpc.r[i].chr, fpc.r[i].s, fpc.r[i].e, fpc.r[i].strand);
      }
    }
    debug_dump("co0", &co0);
    regv_free(&co0);
    for (int i = 0; i < tpc.n; i++) {
      int k = strmap_get(&ids, tpc.r[i].name);
      if (k < 0) strmap_put(&ids, tpc.r[i].name, k = nids++);
      istp[k] = 1;
    }
    plib_free(&ref);
    plib_free(&s1);
    plib_free(&s2);
    free(hit[0]);
    free(hit[1]);

    // cat tp fp | annotatePeaks.pl - none -size 150 -d <dirs>
    regv_t cat, uniq, sized;
    memset(&cat, 0, sizeof(cat));
    regv_append(&cat, &tpc);
    regv_append(&cat, &fpc);
    regv_free(&tpc);
    regv_free(&fpc);
    bed2pos_unique(&cat, &uniq);
    adjopts_t a150 = adj_size("150");
    adjust(&uniq, &sized, &a150);
    regv_free(&uniq);
    int ns = sized.n ? sized.n : 1;
    double *ccs = xmalloc(sizeof(double) * ns);
    double *cin = xmalloc(sizeof(double) * ns);
    double *crna = xmalloc(sizeof(double) * ns);
    debug_mark("fp cobound");
    count_regions(&sized, o->cs, 0, TSS_STRAND_SAME, ccs);
    if (o->in) count_regions(&sized, o->in, 0, TSS_STRAND_SAME, cin);
    // RNA-seq in the same windows and just upstream (-rnaRegion), which
    // replaces that value; adjustPeakFile.pl refuses a reversed region and
    // writes nothing.
    regv_t upu;
    memset(&upu, 0, sizeof(upu));
    double *cup = NULL;
    if (o->rna) {
      int haveup = adj_size(o->rnaregion).size.ok;
      if (haveup) {
        adjopts_t aup = adj_size(o->rnaregion);
        regv_t up;
        adjust(&cat, &up, &aup);
        bed2pos_unique(&up, &upu);
        regv_free(&up);
      }
      cup = xmalloc(sizeof(double) * (upu.n ? upu.n : 1));
      const regv_t *rv[2] = {&sized, &upu};
      int given[2] = {0, 1};
      double *ro[2] = {crna, cup};
      count_regions_n(rv, haveup ? 2 : 1, o->rna, given, o->rna_mode, ro);
    }
    regv_free(&cat);
    debug_mark("counted");
    double cs_tot = perl_num(o->cs_total);
    double in_tot = o->in ? perl_num(o->in_total) : 0;
    double rna_tot = o->rna ? perl_num(o->rna_total) : 0;
    int nd = nids ? nids : 1;
    double *vcs = xcalloc(nd, sizeof(double));
    double *vin = xcalloc(nd, sizeof(double));
    double *vrna = xcalloc(nd, sizeof(double));
    char *have = xcalloc(nd, 1);       // in the -size 150 output
    char *have_rna = xcalloc(nd, 1);   // RNAseq value set
    char buf[64];
    for (int i = 0; i < sized.n; i++) {
      int k = strmap_get(&ids, sized.r[i].name);
      if (k < 0) continue;
      have[k] = 1;
      vcs[k] = normalized_count(buf, sizeof(buf), ccs[i], cs_tot);
      if (o->in) vin[k] = normalized_count(buf, sizeof(buf), cin[i], in_tot);
      if (o->rna) {
        vrna[k] = normalized_count(buf, sizeof(buf), crna[i], rna_tot);
        have_rna[k] = 1;
      }
    }
    for (int i = 0; i < upu.n; i++) {
      int k = strmap_get(&ids, upu.r[i].name);
      if (k < 0) continue;
      vrna[k] = normalized_count(buf, sizeof(buf), cup[i], rna_tot);
      have_rna[k] = 1;
    }
    free(cup);
    regv_free(&upu);

    // Input folds for all entries first, then the RNA-seq ones, each able
    // to die before the read threshold is checked (lines 699 and 794). An
    // entry missing from the -size 150 output has csRNA 'na', which Perl
    // reads as 0.
    double *tss = xmalloc(sizeof(double) * nd);
    double *ex = xmalloc(sizeof(double) * nd);
    int nx = 0, ny = 0;
    if (o->in) {
      for (int k = 0; k < nids; k++) {
        if (!have[k]) continue;
        double fold = perl_log2_ratio(vcs[k], vin[k], o->pc, 699);
        if (vcs[k] + vin[k] < MIN_CSRNA_RATIO) continue;
        if (istp[k]) tss[nx++] = fold;
        else ex[ny++] = fold;
      }
      out->ntp = nx;
      out->nfp = ny;
      if (nx >= 1 && ny >= 1) {
        cdf_threshold(tss, nx, ex, ny, 0, o, "input", &out->thresh, &out->maxdiff);
        out->have_thresh = 1;
      } else {
        fprintf(stderr, "Warning - no TSS(true-positives) and/or Exons(false-positives) found\n");
      }
    }
    if (o->rna) {
      nx = ny = 0;
      for (int k = 0; k < nids; k++) {
        if (!have_rna[k]) continue;
        double c = have[k] ? vcs[k] : 0;
        double fold = perl_log2_ratio(c, vrna[k], o->pc, 794);
        if (c + vrna[k] < MIN_CSRNA_RATIO) continue;
        if (istp[k]) tss[nx++] = fold;
        else ex[ny++] = fold;
      }
      out->ntp_rna = nx;
      out->nfp_rna = ny;
      if (nx >= 1 && ny >= 1) {
        cdf_threshold(tss, nx, ex, ny, 1, o, "rna", &out->rthresh, &out->rmaxdiff);
        out->have_rthresh = 1;
      } else {
        fprintf(stderr, "Warning - no TSS(true-positives) and/or Exons(false-positives) found (RNAseq)\n");
      }
    }
    free(tss);
    free(ex);
    free(ccs);
    free(cin);
    free(crna);
    free(vcs);
    free(vin);
    free(vrna);
    free(have);
    free(have_rna);
    free(istp);
    strmap_free(&ids);
    regv_free(&sized);
    regv_free(&fm);
  }

  for (int k = 0; k < junc.n; k++) free(junc.seqs[k]);
  free(junc.seqs);
  strmap_free(&junc.map);
  free(jpos);
  free(jdir);
  free(jset);
  regv_free(&donors);
  regv_free(&gtftss);
  regv_free(&anti);
  regv_free(&single);
  regv_free(&firstex);
  regv_free(&other);
  regv_free(&tp);
  regv_free(&fp);
  regv_free(&diverg);
  regv_free(&clusters);
  free(g.cls);
  regv_free(&g.tss);
  regv_free(&g.exons);
  for (int i = 0; i < g.ngenes; i++) {
    free(g.gene_ids[i]);
    free(g.gene_names[i]);
    free(g.gene_types[i]);
  }
  free(g.gene_ids);
  free(g.gene_names);
  free(g.gene_types);
  for (int i = 0; i < g.nann; i++) {
    free(g.ann[i].id);
    for (int x = 0; x < ANN_NATT; x++) free(g.ann[i].v[x]);
  }
  free(g.ann);
  strmap_free(&g.annmap);
  arena_free();
  strmap_free(&g.acc);
  strmap_free(&g.genemap);
}

void annot_free(annot_result_t *out, int n) {
  for (int i = 0; i < n; i++) {
    annot_row_t *r = &out->rows[i];
    free(r->anngene);
    free(r->trans);
    free(r->gene);
    free(r->symbol);
    free(r->type);
    free(r->dist2donor);
    free(r->donor);
  }
  free(out->rows);
  strmap_free(&chrmap);
  for (int i = 0; i < nchrnames; i++) free(chrnames[i]);
  free(chrnames);
  chrnames = NULL;
  nchrnames = capchrnames = 0;
}
