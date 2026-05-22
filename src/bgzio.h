#ifndef BGZIO_H
#define BGZIO_H

/*
 *   quaqc: QUick Atac-seq Quality Control
 *   Copyright (C) 2024-2026  Benjamin Jean-Marie Tremblay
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

// Thin printf/puts/putc helpers over htslib's BGZF (block-gzip). Used for
// the gzipped genomic-interval outputs (bedGraph, BED, narrowPeak, qscore
// bedGraph) so the files are tabix-indexable while still being valid gzip
// streams readable by gzip(1) / zcat. htslib's BGZF API has bgzf_write but
// no bgzf_printf, so we wrap vsnprintf + bgzf_write ourselves.

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "htslib/bgzf.h"

// Format into a stack buffer (most quaqc output lines are well under 1024
// bytes); fall back to a heap buffer for the rare wide cases. Returns the
// number of bytes written on success, -1 on error.
static inline int bgzf_vprintf_(BGZF *fp, const char *fmt, va_list ap) {
  char buf[1024];
  va_list ap2; va_copy(ap2, ap);
  int n = vsnprintf(buf, sizeof buf, fmt, ap);
  if (n < 0) { va_end(ap2); return -1; }
  if ((size_t) n < sizeof buf) {
    va_end(ap2);
    return bgzf_write(fp, buf, (size_t) n) < 0 ? -1 : n;
  }
  char *big = (char *) malloc((size_t) n + 1);
  if (big == NULL) { va_end(ap2); return -1; }
  vsnprintf(big, (size_t) n + 1, fmt, ap2);
  va_end(ap2);
  int r = bgzf_write(fp, big, (size_t) n) < 0 ? -1 : n;
  free(big);
  return r;
}

static inline int bgzf_printf(BGZF *fp, const char *fmt, ...) {
  va_list ap; va_start(ap, fmt);
  int r = bgzf_vprintf_(fp, fmt, ap);
  va_end(ap);
  return r;
}

static inline int bgzf_puts(BGZF *fp, const char *s) {
  size_t n = strlen(s);
  return bgzf_write(fp, s, n) < 0 ? -1 : (int) n;
}

static inline int bgzf_putc(BGZF *fp, int c) {
  unsigned char ch = (unsigned char) c;
  return bgzf_write(fp, &ch, 1) < 0 ? -1 : 1;
}

#endif
