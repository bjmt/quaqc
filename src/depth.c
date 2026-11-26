/*
 *   quaqc: QUick Atac-seq Quality Control
 *   Copyright (C) 2024-2025  Benjamin Jean-Marie Tremblay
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

#include <stdint.h>
#include "quaqc.h"
#include "depth.h"
#include "bgzio.h"

#ifndef kroundup32
#define kroundup32(x) (--(x), (x)|=(x)>>1, (x)|=(x)>>2, (x)|=(x)>>4, (x)|=(x)>>8, (x)|=(x)>>16, ++(x))
#endif

#define INIT_HIST_SIZE            64
#define BEDGRAPH_MAX_READ_SIZE   300

// A ring buffer over a window of positions [beg, beg + size). For read depths
// and bedGraphs it holds a difference array: each covered block [s, e) adds +1
// at s and -1 at e, and the actual depth is the running sum, carried in run
// as the window is flushed. That makes adding a read O(CIGAR ops) instead of
// O(read length). For BED insertions it holds plain per-position counts.
typedef struct depths_t {
  hts_pos_t beg, end;
  int64_t size;
  int64_t run;
  int64_t *hist;
} depths_t;

#ifdef DEBUG0
static void print_depths(void *depths) {
  depths_t *d = (depths_t *) depths;
  for (int64_t i = 0; i < d->size; i++) {
    fprintf(stderr, "[%d: %*lld]", i, 4, d->hist[i]);
  }
  fputc('\n', stderr);
}
#endif
#ifdef DEBUG0
static void print_hist(int64_t *hist, int max) {
  for (int i = 0; i < max; i++) {
    fprintf(stderr, "[%d: %*lld]", i, 4, hist[i]);
  }
  fputc('\n', stderr);
}
#endif

void *init_depths(void) {
  depths_t *depths = alloc(sizeof(depths_t));
  depths->size = INIT_HIST_SIZE;
  depths->hist = alloc(depths->size * sizeof(int64_t));
  depths->end = -1;
  return (void *) depths;
}

void *init_bedGraph(const params_t *params) {
  depths_t *depths = alloc(sizeof(depths_t));
  depths->size = params->bg_qlen > 0 ? params->bg_qlen : BEDGRAPH_MAX_READ_SIZE;
  depths->size *= 2;
  depths->size += BEDGRAPH_MAX_READ_SIZE + 3;
  kroundup32(depths->size);
  depths->hist = alloc(depths->size * sizeof(int64_t));
  depths->end = -1;
  return (void *) depths;
}

void *init_bed(void) {
  depths_t *depths = alloc(sizeof(depths_t));
  depths->size = 1024; // TODO: Check for optimal value
  depths->hist = alloc(depths->size * sizeof(int64_t));
  depths->end = -1;
  return (void *) depths;
}

void destroy_depths(void *depths) {
  if (depths != NULL) {
    depths_t *d = (depths_t *) depths;
    if (d->size && d->hist != NULL) free(d->hist);
    free(d);
  }
}

static inline void grow_depths(depths_t *d, const int64_t size) {
  const int64_t prev = d->size;
  d->size = size;
  kroundup32(d->size);
  int64_t *hist = alloc(d->size * sizeof(int64_t));
  if (hist == NULL) quit("Out of memory.");
  for (int64_t i = 0; i < prev; i++) {
    hist[(d->beg + i) & (d->size - 1)] = d->hist[(d->beg + i) & (prev - 1)];
  }
  free(d->hist);
  d->hist = hist;
}

// Move the depths of positions [d->beg, upto) into the histogram and advance
// the window to upto. Every -1 sits at or before d->end, so the running depth
// is back to zero past d->end and the rest of a gap is counted in one step.
static inline void flush_depths(depths_t *d, const hts_pos_t upto, int64_t *hist, const int depths_max) {
  const int64_t mask = d->size - 1;
  const hts_pos_t lim = min(upto, d->end + 1);
  int64_t run = d->run;
  hts_pos_t i = d->beg;
  for (int64_t j; i < lim; i++) {
    j = i & mask;
    run += d->hist[j];
    d->hist[j] = 0;
    hist[min(run, depths_max)]++;
  }
  if (i < upto) hist[0] += upto - i;
  d->run = run;
  d->beg = upto;
}

void purge_and_reset_depths(void *depths, int64_t *hist, const int depths_max) {
  depths_t *d = (depths_t *) depths;
  // Positions [beg, end) are counted; the -1 left at end itself is dropped.
  if (d->end >= 0) {
    if (d->end > d->beg) flush_depths(d, d->end, hist, depths_max);
    d->hist[d->end & (d->size - 1)] = 0;
  }
  d->run = 0;
  d->beg = 0;
  d->end = -1;
#ifdef DEBUG0
  print_hist(hist, depths_max);
#endif
}

// Write the bedGraph for positions [b->beg, upto) and advance the window to
// upto. Runs of equal nonzero depth become one line each, but a run is always
// cut at upto, as the per-position version of this code did, so the output is
// unchanged. Past b->end every -1 has been applied, so the rest is all zeros.
static void flush_bedGraph(BGZF *bgfile, depths_t *b, const hts_pos_t upto, const char *chr) {
  const int64_t mask = b->size - 1;
  const hts_pos_t lim = min(upto, b->end + 1);
  const size_t chr_len = strlen(chr);
  int64_t run = b->run, seg_val = run;
  hts_pos_t seg_beg = b->beg, i = b->beg;
  for (int64_t j; i < lim; i++) {
    j = i & mask;
    if (b->hist[j] != 0) {
      if (i > seg_beg && seg_val != 0) {
        bgzf_write_bedgraph(bgfile, chr, chr_len, seg_beg, i, seg_val);
      }
      run += b->hist[j];
      b->hist[j] = 0;
      seg_beg = i;
      seg_val = run;
    }
  }
  if (lim > seg_beg && seg_val != 0) {
    bgzf_write_bedgraph(bgfile, chr, chr_len, seg_beg, lim, seg_val);
  }
  b->run = run;
  b->beg = upto;
}

void purge_and_reset_bedGraph(BGZF *bgfile, void *bedGraph, const char *chr) {
  depths_t *b = (depths_t *) bedGraph;
  if (b->end > b->beg) flush_bedGraph(bgfile, b, b->end, chr);
  for (int64_t i = 0; i < b->size; i++) {
    b->hist[i] = 0;
  }
  b->run = 0;
  b->beg = 0;
  b->end = -1;
}

void purge_and_reset_bed(BGZF *bedfile, void *bed, const char *chr) {
  depths_t *b = (depths_t *) bed;
  const size_t chr_len = strlen(chr);
  for (int64_t j, i = b->beg; i < b->end; i++) {
    j = i & (b->size - 1);
    if (b->hist[j] != 0) {
      bgzf_write_bed3(bedfile, chr, chr_len, i, i + 1, b->hist[j]);
      b->hist[j] = 0;
    }
  }
  b->beg = 0;
  b->end = -1;
}

void add_read_to_bedGraph(BGZF *bgfile, void *bedGraph, const hts_pos_t qbeg0, hts_pos_t qbeg, const hts_pos_t qend, const char *chr) {
  depths_t *b = (depths_t *) bedGraph;
  if (b->end == -1) {
    b->beg = qbeg0;
    b->end = qend;
  }
  if (qbeg0 > b->beg) flush_bedGraph(bgfile, b, qbeg0, chr);
  // Coverage never starts before the flushed window; this only matters for
  // reads shorter than the Tn5 shifts, where it used to wrap the ring buffer.
  if (qbeg < b->beg) qbeg = b->beg;
  if (qend <= qbeg) return;
  // The -1 lands on qend, so the window must hold [b->beg, qend].
  if (qend - b->beg >= b->size) grow_depths(b, qend - b->beg + 1);
  if (qend > b->end) b->end = qend;
  b->hist[qbeg & (b->size - 1)]++;
  b->hist[qend & (b->size - 1)]--;
}

void add_insertion_to_bed(BGZF *bedfile, void *bed, const hts_pos_t qbeg0, const hts_pos_t insertion, const char *chr) {
  depths_t *b = (depths_t *) bed;
  if (b->end == -1) {
    b->beg = qbeg0;
    b->end = insertion + 1;
  }
  if (insertion - qbeg0 > b->size) grow_depths(b, insertion - qbeg0);
  if (qbeg0 > b->beg) {
    const size_t chr_len = strlen(chr);
    for (int64_t j, i = b->beg; i < qbeg0; i++) {
      j = i & (b->size - 1);
      if (b->hist[j] != 0) {
        bgzf_write_bed3(bedfile, chr, chr_len, i, i + 1, b->hist[j]);
        b->hist[j] = 0;
      }
    }
    b->beg = qbeg0;
  }
  if ((insertion+1) > b->end) b->end = insertion + 1;
  b->hist[insertion & (b->size - 1)]++;
}

void add_read_to_depths(const bam1_t *aln, const hts_pos_t qend, void *depths, int64_t *hist, const int depths_max) {
  const hts_pos_t beg = aln->core.pos, qlen = 1 + qend - aln->core.pos;
  const uint32_t *cigar = bam_get_cigar(aln);
  depths_t *d = (depths_t *) depths;
  if (beg > d->beg) flush_depths(d, beg, hist, depths_max);
  // The -1 for the last block lands on qend, so the window must hold qlen
  // positions starting at beg.
  if (qlen > d->size) grow_depths(d, qlen);
  if (qend > d->end) d->end = qend;
  static const int query[16] = {
  //M I D N  S H P =  X B ? ?  ? ? ? ?
    1,0,0,0, 0,0,0,1, 1,0,0,0, 0,0,0,0
  };
  const int64_t mask = d->size - 1;
  // r is the offset from the alignment start on the reference, so it only
  // advances on ops that consume reference bases (M, D, N, =, X).
  for (int k = 0, r = 0, b, op; k < aln->core.n_cigar; k++) {
    op = bam_cigar_op(cigar[k]);
    b = bam_cigar_oplen(cigar[k]);
    if (query[op] && b > 0) {
      d->hist[(beg + r) & mask]++;
      d->hist[(beg + r + b) & mask]--;
    }
    if (bam_cigar_type(op) & 2) r += b;
  }
#ifdef DEBUG0
  print_depths(depths);
#endif
}
