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

// Threads for per-chromosome work (-cpu). Each task writes only its own
// results, which the caller merges in a fixed order afterwards, so output
// does not depend on the number of threads or on their timing.

#ifndef CSRNATSS_POOL_H
#define CSRNATSS_POOL_H

extern int csr_threads;   // -cpu, at least 1

// Sets csr_threads from a -cpu value (anything below 1 means 1).
void pool_set_threads(const char *val);

// Runs fn(ctx, task, worker) for every task in `order` (all of 0..n-1, in
// the order they should be started) on up to csr_threads threads. `worker`
// identifies the thread (0 .. pool_workers(n) - 1) for per-thread scratch.
void pool_for(int n, const int *order,
    void (*fn)(void *ctx, int task, int worker), void *ctx);
int pool_workers(int n);

// Task order for pool_for: heaviest first, so a large chromosome does not
// start last and leave the other threads idle. Ties keep index order.
int *pool_order(const long *weight, int n);

// A queue for work produced while it runs: pool_submit blocks while
// csr_threads tasks are queued or running, which bounds the memory they
// hold; pool_finish waits for all of them.
typedef struct pool_s pool_t;
pool_t *pool_start(void);
void pool_submit(pool_t *p, void (*fn)(void *arg), void *arg);
void pool_finish(pool_t *p);

#endif
