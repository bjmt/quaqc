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
#include <stdint.h>
#include <inttypes.h>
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

// Hand-rolled formatting for the per-read and per-position output lines,
// which are written often enough that vsnprintf shows up in profiles. Build a
// line in a caller-owned buffer with these, then write it with one bgzf_write.
// BGZF_LINE_MAX bounds the fixed-width parts of a line; callers fall back to
// bgzf_printf when a long chromosome or read name would not fit.

#define BGZF_LINE_MAX  1024
#define BGZF_LINE_FIXED  96  // Room for up to four integers plus separators.

static inline char *bgzf_fmt_str(char *p, const char *s, const size_t n) {
  memcpy(p, s, n);
  return p + n;
}

static inline char *bgzf_fmt_i64(char *p, const int64_t v) {
  char tmp[20];
  int n = 0;
  uint64_t u = v < 0 ? (uint64_t) 0 - (uint64_t) v : (uint64_t) v;
  if (v < 0) *p++ = '-';
  do { tmp[n++] = (char) ('0' + u % 10); u /= 10; } while (u);
  while (n) *p++ = tmp[--n];
  return p;
}

// "chr\tbeg\tend\n", written count times (count >= 1).
static inline int bgzf_write_bed3(BGZF *fp, const char *chr, const size_t chr_len,
    const int64_t beg, const int64_t end, int64_t count) {
  if (chr_len + BGZF_LINE_FIXED > BGZF_LINE_MAX) {
    for (; count > 0; count--) {
      if (bgzf_printf(fp, "%s\t%" PRId64 "\t%" PRId64 "\n", chr, beg, end) < 0) return -1;
    }
    return 0;
  }
  char buf[BGZF_LINE_MAX], *p = buf;
  p = bgzf_fmt_str(p, chr, chr_len); *p++ = '\t';
  p = bgzf_fmt_i64(p, beg); *p++ = '\t';
  p = bgzf_fmt_i64(p, end); *p++ = '\n';
  for (; count > 0; count--) {
    if (bgzf_write(fp, buf, (size_t) (p - buf)) < 0) return -1;
  }
  return 0;
}

// "chr\tbeg\tend\tvalue\n"
static inline int bgzf_write_bedgraph(BGZF *fp, const char *chr, const size_t chr_len,
    const int64_t beg, const int64_t end, const int64_t value) {
  if (chr_len + BGZF_LINE_FIXED > BGZF_LINE_MAX) {
    return bgzf_printf(fp, "%s\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\n", chr, beg, end, value) < 0 ? -1 : 0;
  }
  char buf[BGZF_LINE_MAX], *p = buf;
  p = bgzf_fmt_str(p, chr, chr_len); *p++ = '\t';
  p = bgzf_fmt_i64(p, beg); *p++ = '\t';
  p = bgzf_fmt_i64(p, end); *p++ = '\t';
  p = bgzf_fmt_i64(p, value); *p++ = '\n';
  return bgzf_write(fp, buf, (size_t) (p - buf)) < 0 ? -1 : 0;
}

#endif
