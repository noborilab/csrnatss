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

#include <pthread.h>
#include <stdlib.h>
#include "pool.h"
#include "util.h"

int csr_threads = 1;

void pool_set_threads(const char *val) {
  long n = strtol(val, NULL, 10);
  csr_threads = n < 1 ? 1 : n > 1024 ? 1024 : (int)n;
}

int pool_workers(int n) {
  int t = csr_threads < 1 ? 1 : csr_threads;
  return n < t ? (n < 1 ? 1 : n) : t;
}

static const long *order_weight;

static int cmp_weight(const void *a, const void *b) {
  int x = *(const int *)a, y = *(const int *)b;
  long wx = order_weight[x], wy = order_weight[y];
  if (wx != wy) return wx > wy ? -1 : 1;
  return x < y ? -1 : x > y;
}

// Called from the main thread only, so the static is safe.
int *pool_order(const long *weight, int n) {
  int *order = xmalloc(sizeof(int) * (n ? n : 1));
  for (int i = 0; i < n; i++) order[i] = i;
  order_weight = weight;
  if (n > 1) qsort(order, n, sizeof(int), cmp_weight);
  return order;
}

typedef struct {
  int n;
  const int *order;
  void (*fn)(void *, int, int);
  void *ctx;
  int next;
  pthread_mutex_t lock;
} for_t;

typedef struct {
  for_t *f;
  int worker;
} for_arg_t;

static void *for_worker(void *arg) {
  for_arg_t *a = arg;
  for_t *f = a->f;
  for (;;) {
    pthread_mutex_lock(&f->lock);
    int i = f->next++;
    pthread_mutex_unlock(&f->lock);
    if (i >= f->n) break;
    f->fn(f->ctx, f->order ? f->order[i] : i, a->worker);
  }
  return NULL;
}

void pool_for(int n, const int *order,
    void (*fn)(void *ctx, int task, int worker), void *ctx) {
  int t = pool_workers(n);
  if (t <= 1) {
    for (int i = 0; i < n; i++) fn(ctx, order ? order[i] : i, 0);
    return;
  }
  for_t f = {n, order, fn, ctx, 0, PTHREAD_MUTEX_INITIALIZER};
  pthread_t *th = xmalloc(sizeof(pthread_t) * t);
  for_arg_t *args = xmalloc(sizeof(for_arg_t) * t);
  for (int w = 0; w < t; w++) {
    args[w].f = &f;
    args[w].worker = w;
    if (pthread_create(&th[w], NULL, for_worker, &args[w]) != 0) {
      quit("Could not start a thread");
    }
  }
  for (int w = 0; w < t; w++) pthread_join(th[w], NULL);
  pthread_mutex_destroy(&f.lock);
  free(th);
  free(args);
}

typedef struct job_s {
  void (*fn)(void *);
  void *arg;
  struct job_s *next;
} job_t;

struct pool_s {
  pthread_t *th;
  int nth;
  job_t *head, *tail;
  int pending;   // queued or running
  int done;
  pthread_mutex_t lock;
  pthread_cond_t work, room;
};

static void *queue_worker(void *arg) {
  pool_t *p = arg;
  for (;;) {
    pthread_mutex_lock(&p->lock);
    while (p->head == NULL && !p->done) pthread_cond_wait(&p->work, &p->lock);
    job_t *j = p->head;
    if (j == NULL) {
      pthread_mutex_unlock(&p->lock);
      break;
    }
    p->head = j->next;
    if (p->head == NULL) p->tail = NULL;
    pthread_mutex_unlock(&p->lock);
    j->fn(j->arg);
    free(j);
    pthread_mutex_lock(&p->lock);
    p->pending--;
    pthread_cond_broadcast(&p->room);
    pthread_mutex_unlock(&p->lock);
  }
  return NULL;
}

pool_t *pool_start(void) {
  pool_t *p = xcalloc(1, sizeof(pool_t));
  p->nth = csr_threads < 1 ? 1 : csr_threads;
  pthread_mutex_init(&p->lock, NULL);
  pthread_cond_init(&p->work, NULL);
  pthread_cond_init(&p->room, NULL);
  if (p->nth > 1) {
    p->th = xmalloc(sizeof(pthread_t) * p->nth);
    for (int w = 0; w < p->nth; w++) {
      if (pthread_create(&p->th[w], NULL, queue_worker, p) != 0) {
        quit("Could not start a thread");
      }
    }
  }
  return p;
}

void pool_submit(pool_t *p, void (*fn)(void *arg), void *arg) {
  if (p->nth <= 1) {
    fn(arg);
    return;
  }
  job_t *j = xmalloc(sizeof(job_t));
  j->fn = fn;
  j->arg = arg;
  j->next = NULL;
  pthread_mutex_lock(&p->lock);
  while (p->pending >= p->nth) pthread_cond_wait(&p->room, &p->lock);
  p->pending++;
  if (p->tail) p->tail->next = j; else p->head = j;
  p->tail = j;
  pthread_cond_signal(&p->work);
  pthread_mutex_unlock(&p->lock);
}

void pool_finish(pool_t *p) {
  if (p->nth > 1) {
    pthread_mutex_lock(&p->lock);
    p->done = 1;
    pthread_cond_broadcast(&p->work);
    pthread_mutex_unlock(&p->lock);
    for (int w = 0; w < p->nth; w++) pthread_join(p->th[w], NULL);
    free(p->th);
  }
  pthread_mutex_destroy(&p->lock);
  pthread_cond_destroy(&p->work);
  pthread_cond_destroy(&p->room);
  free(p);
}
