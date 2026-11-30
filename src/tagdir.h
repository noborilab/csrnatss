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

// Reading HOMER tag directories the way findPeaks does: tagInfo.txt is parsed
// by TagLibrary::readTagInfo, the chromosomes are whatever <chr>.tags.tsv
// files exist (TagLibrary::readTagDirectory), and each chromosome is loaded
// by ChrTags::readTagFile plus ChrTags::optimizeTags. Only one chromosome is
// held in memory at a time.

#ifndef CSRNATSS_TAGDIR_H
#define CSRNATSS_TAGDIR_H

// Same layout as HOMER's Tag class (SeqTag.h). qsort() with HOMER's
// comparators must see the same element size and contents for tied elements
// to end up in the same order.
typedef struct homer_tag_s {
  int p;      // 1-based 5' position
  int len;    // read length (-1 if absent)
  float v;    // tag count
  char d;     // strand: 0 = +, 1 = -
} homer_tag_t;

typedef struct tagdir_s {
  char *dir;
  char *genome;
  double total_tags;          // from the genome= line of tagInfo.txt
  long long total_positions;
  long long gsize_estimate;   // gsizeEstimate=
  int paired_end;             // pairedEnd=true
  int single_file;            // singleTagFile=true
  int methyl_c;               // mC=true
  int nchr;
  char **chr;                 // sorted with homer_chrcmp()
  char **path;                // tag file of each chromosome
} tagdir_t;

typedef struct chrtags_s {
  homer_tag_t *tags;
  int n;
  int cap;
  double total_tags;          // ChrTags::totalTags after loading
  long long apparent_size;    // ChrTags::appearentSize (largest position)
} chrtags_t;

tagdir_t *tagdir_open(const char *dir);
void tagdir_free(tagdir_t *td);

// Loads chromosome i of the directory into ct, reusing its buffer.
void tagdir_load_chr(const tagdir_t *td, int i, chrtags_t *ct);
void chrtags_free(chrtags_t *ct);

// HOMER's cmpTags (SeqTag.cpp), including its comparison of read lengths
// after truncation to char.
int homer_cmp_tags(const void *a, const void *b);

#endif
