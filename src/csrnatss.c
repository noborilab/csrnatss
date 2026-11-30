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
#include "homerutil.h"
#include "pool.h"
#include "tagdir.h"
#include "callcs.h"
#include "shape.h"
#include "compat.h"
#include "tsspeaks.h"
#include "util.h"
#include "version.h"

static void usage_main(FILE *fp) {
  fprintf(fp,
    "csrnatss v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
    "A port of HOMER's csRNA-seq TSS caller (HOMER by Christopher Benner).\n"
    "\n"
    "Usage: csrnatss <command> [options]\n"
    "\n"
    "Commands:\n"
    "  call        call TSS clusters like findcsRNATSS.pl\n"
    "  findpeaks   cluster tags into TSS regions, like `findPeaks -style tss`\n"
    "  shape       TSS shape of given regions, like tssUtils' tssShapeFromBigWig\n"
    "\n"
    "Run `csrnatss <command> -h` for the options of a command.\n"
    "\n"
    "This program comes with ABSOLUTELY NO WARRANTY. It is free software,\n"
    "distributed under the GNU General Public License version 3 or later.\n",
    CSRNATSS_VERSION, CSRNATSS_YEAR);
}

static void usage_findpeaks(FILE *fp) {
  fprintf(fp,
    "Usage: csrnatss findpeaks <tag directory> [options]\n"
    "\n"
    "Finds transcription start regions in a HOMER tag directory. The output is\n"
    "identical to `findPeaks <tag directory> -style tss [options]` and goes to\n"
    "stdout unless -o is given. One of -ntagThreshold or -tagThreshold is\n"
    "required (HOMER's FDR mode is not implemented).\n"
    "\n"
    "Options (as in findPeaks):\n"
    "  -style tss            accepted for compatibility; tss is the only style\n"
    "  -size <int>           peak size (default 150)\n"
    "  -minDist <int>        minimum distance between peaks (default 2 x size)\n"
    "  -ntagThreshold <num>  tags per peak, per 10 million tags (see -norm)\n"
    "  -tagThreshold <num>   tags per peak, not normalized\n"
    "  -L <num>              fold over local signal required (default 2, 0 skips\n"
    "                        local filtering)\n"
    "  -LP <num>             Poisson p-value over local signal (default 1e-4)\n"
    "  -localSize <int>      local region size (default 10000)\n"
    "  -norm <num>           tag total for normalization (default 1e7)\n"
    "  -gsize <num>          genome size (default 2e9, or the tag directory's\n"
    "                        gsizeEstimate when smaller)\n"
    "  -homerCompat          reproduce HOMER exactly, bugs included\n"
    "  -cpu <int>            threads, one chromosome each (default 1); the\n"
    "                        output does not depend on it\n"
    "  -o <file|auto>        output file (default stdout; auto writes\n"
    "                        <tag directory>/tsr.txt)\n"
    "  -h                    show this help\n");
}

static char *join_args(int argc, char **argv) {
  size_t len = 1;
  for (int i = 0; i < argc; i++) len += strlen(argv[i]) + 1;
  char *cmd = xmalloc(len);
  cmd[0] = '\0';
  for (int i = 0; i < argc; i++) {
    if (i) strcat(cmd, " ");
    strcat(cmd, argv[i]);
  }
  return cmd;
}

static const char *next_arg(int argc, char **argv, int *i) {
  if (*i + 1 >= argc) quit("Missing value for %s", argv[*i]);
  return argv[++(*i)];
}

static int cmd_findpeaks(int argc, char **argv, char *cmd) {
  if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
    usage_findpeaks(argc < 2 ? stderr : stdout);
    return argc < 2 ? EXIT_FAILURE : EXIT_SUCCESS;
  }
  if (argv[1][0] == '-') quit("First argument needs to be a <tag directory>");
  const char *dir = argv[1];
  const char *outfile = NULL;
  tss_params_t par;
  tss_params_default(&par);
  int homer_compat = 0;

  // Malformed numbers keep the default, as with findPeaks' sscanf().
  for (int i = 2; i < argc; i++) {
    const char *a = argv[i];
    if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
      usage_findpeaks(stdout);
      return EXIT_SUCCESS;
    } else if (strcmp(a, "-homerCompat") == 0) {
      homer_compat = 1;
    } else if (strcmp(a, "-cpu") == 0) {
      pool_set_threads(next_arg(argc, argv, &i));
    } else if (strcmp(a, "-style") == 0) {
      const char *s = next_arg(argc, argv, &i);
      if (strcmp(s, "tss") != 0 && strcmp(s, "tsr") != 0) {
        quit("Only -style tss is supported");
      }
    } else if (strcmp(a, "-o") != 0 && a[0] == '-' &&
        i + 1 < argc && tss_params_set(&par, a, argv[i + 1])) {
      i++;
    } else if (strcmp(a, "-o") == 0) {
      outfile = next_arg(argc, argv, &i);
    } else {
      quit("Unknown or unsupported option: %s (see csrnatss findpeaks -h)", a);
    }
  }
  compat_set(homer_compat);
  if (!par.have_thresh) {
    quit("One of -ntagThreshold or -tagThreshold is required");
  }
  if (par.peak_size < 1) quit("-size must be at least 1");

  tagdir_t *td = tagdir_open(dir);
  fprintf(stderr, "\tFragment Length = 1\n");

  tss_result_t res;
  tss_cluster_run(&res, &par, td);

  FILE *fp = stdout;
  char *autofile = NULL;
  if (outfile != NULL && strcmp(outfile, "auto") == 0) {
    // findPeaks.cpp writes <tag directory>/tsr.txt for -style tss
    size_t len = strlen(dir) + 16;
    autofile = xmalloc(len);
    snprintf(autofile, len, "%s/tsr.txt", dir);
    outfile = autofile;
  }
  if (outfile != NULL) {
    fp = fopen(outfile, "w");
    if (fp == NULL) quit("Could not open %s for writing", outfile);
  }
  tss_print_header(fp, &res, &par, dir, cmd);
  tss_print_peaks(fp, &res, &par, td);
  if (fp != stdout) {
    if (fclose(fp) != 0) quit("Error writing %s", outfile);
  } else if (fflush(stdout) != 0) {
    quit("Error writing output");
  }
  free(autofile);
  tss_result_free(&res);
  tagdir_free(td);
  return EXIT_SUCCESS;
}

int main(int argc, char **argv) {
  if (argc < 2) {
    usage_main(stderr);
    return EXIT_FAILURE;
  }
  if (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
    usage_main(stdout);
    return EXIT_SUCCESS;
  }
  if (strcmp(argv[1], "-v") == 0 || strcmp(argv[1], "--version") == 0) {
    printf("csrnatss %s\n", CSRNATSS_VERSION);
    return EXIT_SUCCESS;
  }
  char *cmd = join_args(argc, argv);
  int rv;
  if (strcmp(argv[1], "findpeaks") == 0) {
    rv = cmd_findpeaks(argc - 1, argv + 1, cmd);
  } else if (strcmp(argv[1], "call") == 0) {
    rv = cmd_call(argc - 1, argv + 1, cmd);
  } else if (strcmp(argv[1], "shape") == 0) {
    rv = cmd_shape(argc - 1, argv + 1, cmd);
  } else {
    fprintf(stderr, "[E::main] Unknown command: %s\n\n", argv[1]);
    usage_main(stderr);
    rv = EXIT_FAILURE;
  }
  free(cmd);
  return rv;
}
