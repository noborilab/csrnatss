/* A shell sort with qsort()'s interface, for testing only: run_default.sh
 * builds csrnatss with it in place of the C library's qsort() (whose tie
 * order it does not share) and checks that default output is unchanged. */
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

void csr_alt_qsort(void *base, size_t n, size_t w,
    int (*cmp)(const void *, const void *)) {
  char *b = base;
  char *tmp = malloc(w ? w : 1);
  for (size_t gap = n / 2; gap > 0; gap /= 2) {
    for (size_t i = gap; i < n; i++) {
      memcpy(tmp, b + i * w, w);
      size_t j = i;
      while (j >= gap && cmp(b + (j - gap) * w, tmp) > 0) {
        memcpy(b + j * w, b + (j - gap) * w, w);
        j -= gap;
      }
      memcpy(b + j * w, tmp, w);
    }
  }
  free(tmp);
}
