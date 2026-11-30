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

// The `call` command: findcsRNATSS.pl (HOMER) on the path without gene
// annotation, i.e. no -gtf and -genome either omitted, "none" or a FASTA
// file. Everything the Perl script runs on that path is reproduced here:
// the initial findPeaks call, the annotatePeaks.pl/getPeakTags
// quantifications, the input filter and the four output files.

#ifndef CSRNATSS_CALLCS_H
#define CSRNATSS_CALLCS_H

int cmd_call(int argc, char **argv, const char *cmd);

#endif
