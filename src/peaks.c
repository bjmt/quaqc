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

// MACS3-style no-control peak calling (Pass B; see peaks.h). Segments of the
// insertion pileup are scored against a local Poisson lambda, only those at or
// above the p-value floor implied by the q cutoff are kept (q <= p), and a
// genome-wide Benjamini-Hochberg correction over them gives q-values.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <limits.h>
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/kfunc.h"
#include "htslib/khash.h"
#include "quaqc.h"
#include "bam.h"
#include "output.h"
#include "peaks.h"
#include "bgzio.h"

#define PEAKS_MAX_LOG10  3000.0
#define PEAKS_LN10       2.302585092994046   // ln(10), for nat->log10 conversion


// --- small growable-array helper -------------------------------------------------

#define ARR_PUSH(arr, n, m, val) do {                                  \
    if ((n) == (m)) {                                                  \
      (m) = (m) ? (m) * 2 : 1024;                                      \
      void *_p = realloc((arr), (m) * sizeof(*(arr)));                 \
      if (_p == NULL) quit("Out of memory during peak calling.");      \
      (arr) = _p;                                                      \
    }                                                                  \
    (arr)[(n)++] = (val);                                              \
  } while (0)

// A retained scored breakpoint segment [beg, end) on one chromosome.
typedef struct {
  int       tid;
  hts_pos_t beg, end;
  int64_t   pileup;
  double    lambda;
  double    pscore;    // -log10 p
  double    qscore;    // filled after Benjamini-Hochberg
} seg_t;

// Lazy-max-heap entry on the topographic-prominence ratio.
typedef struct { double r; int64_t m, n; } heap_t;

// Scratch for emit_peak_split, reused across a sample's peaks.
typedef struct {
  // sized to the peak's n_parts (parts overlapping the peak interval).
  int64_t   *idx, *maxima;
  int64_t   cap_parts;
  // sized to the peak's nmax (number of local-max candidates).
  int64_t   *valley_p, *prev_l, *next_l;
  hts_pos_t *valley_e, *splits;
  int8_t    *alive;
  int64_t   cap_max;
  // Lazy max-heap of {ratio, m, n}; holds up to 2*nmax entries.
  heap_t   *heap;
  int64_t   cap_heap;
} split_scratch_t;

static void scratch_init(split_scratch_t *sc) { memset(sc, 0, sizeof(*sc)); }

static void scratch_free(split_scratch_t *sc) {
  free(sc->idx); free(sc->maxima);
  free(sc->valley_p); free(sc->valley_e);
  free(sc->prev_l); free(sc->next_l); free(sc->splits);
  free(sc->alive); free(sc->heap);
  memset(sc, 0, sizeof(*sc));
}

// Grow scratch to n_parts part entries, nmax maxima and 2*nmax heap entries.
static void scratch_reserve(split_scratch_t *sc, int64_t n_parts, int64_t nmax) {
  if (n_parts > sc->cap_parts) {
    int64_t c = sc->cap_parts ? sc->cap_parts : 64;
    while (c < n_parts) c *= 2;
    void *p1 = realloc(sc->idx,    c * sizeof(int64_t));
    void *p2 = realloc(sc->maxima, c * sizeof(int64_t));
    if (p1 == NULL || p2 == NULL) quit("Out of memory growing split scratch.");
    sc->idx = p1; sc->maxima = p2; sc->cap_parts = c;
  }
  if (nmax > sc->cap_max) {
    int64_t c = sc->cap_max ? sc->cap_max : 64;
    while (c < nmax) c *= 2;
    void *p1 = realloc(sc->valley_p, c * sizeof(int64_t));
    void *p2 = realloc(sc->valley_e, c * sizeof(hts_pos_t));
    void *p3 = realloc(sc->prev_l,   c * sizeof(int64_t));
    void *p4 = realloc(sc->next_l,   c * sizeof(int64_t));
    void *p5 = realloc(sc->splits,   c * sizeof(hts_pos_t));
    void *p6 = realloc(sc->alive,    c * sizeof(int8_t));
    if (!p1 || !p2 || !p3 || !p4 || !p5 || !p6) quit("Out of memory growing split scratch.");
    sc->valley_p = p1; sc->valley_e = p2;
    sc->prev_l   = p3; sc->next_l   = p4;
    sc->splits   = p5; sc->alive    = p6;
    sc->cap_max  = c;
  }
  int64_t need_heap = 2 * nmax;
  if (need_heap > sc->cap_heap) {
    int64_t c = sc->cap_heap ? sc->cap_heap : 128;
    while (c < need_heap) c *= 2;
    void *p = realloc(sc->heap, c * sizeof(heap_t));
    if (!p) quit("Out of memory growing split scratch heap.");
    sc->heap = p; sc->cap_heap = c;
  }
}

// --- max-heap on .r (larger == worse boundary, popped first) ----------------

static inline void heap_swap(heap_t *a, heap_t *b) { heap_t t = *a; *a = *b; *b = t; }
static inline void heap_sift_up(heap_t *h, int64_t i) {
  while (i > 0) {
    int64_t p = (i - 1) / 2;
    if (h[p].r >= h[i].r) break;
    heap_swap(&h[p], &h[i]); i = p;
  }
}
static inline void heap_sift_down(heap_t *h, int64_t n, int64_t i) {
  for (;;) {
    int64_t l = 2 * i + 1, r = 2 * i + 2, best = i;
    if (l < n && h[l].r > h[best].r) best = l;
    if (r < n && h[r].r > h[best].r) best = r;
    if (best == i) break;
    heap_swap(&h[i], &h[best]); i = best;
  }
}
static inline void heap_push(heap_t *h, int64_t *n, heap_t e) {
  h[(*n)++] = e; heap_sift_up(h, *n - 1);
}
static inline int heap_pop_top(heap_t *h, int64_t *n, heap_t *out) {
  if (*n == 0) return 0;
  *out = h[0];
  if (--(*n) > 0) { h[0] = h[*n]; heap_sift_down(h, *n, 0); }
  return 1;
}

// --- stats ----------------------------------------------------------------------

// -log10 P(X >= k | Poisson(lambda)) via kf_gammap, clamped. If that underflows,
// use the tail's dominant first term in log space instead.
static double poisson_log10p(const int64_t k, double lambda) {
  if (k <= 0) return 0.0;
  if (lambda < 1e-100) lambda = 1e-100;
  double p = kf_gammap((double) k, lambda);
  if (p > 0.0 && p < 1.0) {
    double v = -log10(p);
    if (v > PEAKS_MAX_LOG10) v = PEAKS_MAX_LOG10;
    if (v < 0.0) v = 0.0;
    return v;
  }
  if (p >= 1.0) return 0.0;
  // -ln P ~ lambda - k ln(lambda) + lgamma(k + 1)
  const double v_nat = lambda - (double) k * log(lambda)
                     + kf_lgamma((double) k + 1.0);
  double v = v_nat / PEAKS_LN10;
  if (v > PEAKS_MAX_LOG10) v = PEAKS_MAX_LOG10;
  if (v < 0.0) v = 0.0;
  return v;
}

// Number of sorted cut sites in [lo, hi) via binary search.
static int64_t cuts_in(const hts_pos_t *cuts, const int64_t n,
    const hts_pos_t lo, const hts_pos_t hi) {
  // first index with cuts[i] >= lo
  int64_t a = 0, b = n;
  while (a < b) { int64_t m = (a + b) / 2; if (cuts[m] < lo) a = m + 1; else b = m; }
  int64_t left = a;
  // first index with cuts[i] >= hi
  a = left; b = n;
  while (a < b) { int64_t m = (a + b) / 2; if (cuts[m] < hi) a = m + 1; else b = m; }
  return a - left;
}

// --- sorting cut sites -----------------------------------------------------------

// LSD radix sort of non-negative positions; tmp must hold n values.
#define RADIX_BITS 11
#define RADIX_SIZE (1 << RADIX_BITS)
static void radix_sort_pos(hts_pos_t *a, hts_pos_t *tmp, const int64_t n) {
  if (n < 64) {
    for (int64_t i = 1; i < n; i++) {
      hts_pos_t v = a[i]; int64_t j = i;
      while (j > 0 && a[j - 1] > v) { a[j] = a[j - 1]; j--; }
      a[j] = v;
    }
    return;
  }
  hts_pos_t mx = 0;
  for (int64_t i = 0; i < n; i++) if (a[i] > mx) mx = a[i];
  hts_pos_t *src = a, *dst = tmp;
  for (int shift = 0; shift < 64 && (mx >> shift) > 0; shift += RADIX_BITS) {
    int64_t cnt[RADIX_SIZE + 1];
    memset(cnt, 0, sizeof(cnt));
    for (int64_t i = 0; i < n; i++) cnt[((src[i] >> shift) & (RADIX_SIZE - 1)) + 1]++;
    for (int k = 0; k < RADIX_SIZE; k++) cnt[k + 1] += cnt[k];
    for (int64_t i = 0; i < n; i++) dst[cnt[(src[i] >> shift) & (RADIX_SIZE - 1)]++] = src[i];
    hts_pos_t *t = src; src = dst; dst = t;
  }
  if (src != a) memcpy(a, src, (size_t) n * sizeof(hts_pos_t));
}

// --- Poisson score cache ---------------------------------------------------------

// Scores keyed by (pileup, llocal count), or (pileup, BG) when lambda_bg wins.
// Windows clipped by a chromosome end are not cached.
KHASH_MAP_INIT_INT64(pscore, double)

#define PSCORE_CACHE_MAX  (1 << 22)
#define PSCORE_KEY_BG     0xffffffffULL

// --- Pass B: score one nuclear chromosome ----------------------------------------

// Sweep event positions, each monotone in the cut site. Windows are truncated
// (not shifted) at either chromosome end, as in MACS3.
static inline hts_pos_t ev_pile_beg(const hts_pos_t c, const hts_pos_t hext) {
  return c - hext < 0 ? 0 : c - hext;
}
static inline hts_pos_t ev_pile_end(const hts_pos_t c, const hts_pos_t hext,
    const hts_pos_t ext, const hts_pos_t seqlen) {
  const hts_pos_t e = c - hext + ext;
  return e > seqlen ? seqlen : e;
}
static inline hts_pos_t ev_lloc_beg(const hts_pos_t c, const hts_pos_t hL) {
  return c - hL < 0 ? 0 : c - hL;
}
static inline hts_pos_t ev_lloc_end(const hts_pos_t c, const hts_pos_t hL, const hts_pos_t seqlen) {
  return c + hL > seqlen ? seqlen : c + hL;
}

// --- insertion sites from Pass A -------------------------------------------------

// 32-bit positions; longer chromosomes are not stored and get re-read.
struct peak_cuts_t {
  int n_targets;
  uint32_t **cuts;
  int64_t *n, *m;
  bool *stored;
};

peak_cuts_t *peak_cuts_init(const bam_hdr_t *hdr) {
  peak_cuts_t *pc = alloc(sizeof(peak_cuts_t));
  pc->n_targets = hdr->n_targets;
  pc->cuts   = alloc(sizeof(uint32_t *) * hdr->n_targets);
  pc->n      = alloc(sizeof(int64_t) * hdr->n_targets);
  pc->m      = alloc(sizeof(int64_t) * hdr->n_targets);
  pc->stored = alloc(sizeof(bool) * hdr->n_targets);
  for (int i = 0; i < hdr->n_targets; i++) {
    pc->stored[i] = (uint64_t) hdr->target_len[i] <= UINT32_MAX;
  }
  return pc;
}

void peak_cuts_add(peak_cuts_t *pc, const int tid, const hts_pos_t cut) {
  if (!pc->stored[tid]) return;
  ARR_PUSH(pc->cuts[tid], pc->n[tid], pc->m[tid], (uint32_t) cut);
}

static void peak_cuts_free_tid(peak_cuts_t *pc, const int tid) {
  free(pc->cuts[tid]);
  pc->cuts[tid] = NULL;
  pc->n[tid] = pc->m[tid] = 0;
}

void peak_cuts_destroy(peak_cuts_t *pc) {
  if (pc == NULL) return;
  for (int i = 0; i < pc->n_targets; i++) free(pc->cuts[i]);
  free(pc->cuts); free(pc->n); free(pc->m); free(pc->stored);
  free(pc);
}

// Append one chromosome's insertion sites by re-reading it from the BAM.
static void collect_cuts_reread(htsFile *bam, bam_hdr_t *hdr, const int tid,
    const hts_pos_t seqlen, const params_t *params,
    hts_pos_t **cuts, int64_t *n_cuts, int64_t *m_cuts) {
  const char *seq = hdr->target_name[tid];
  hts_itr_t *itr = sam_itr_querys(bam->idx, hdr, seq);
  if (itr == NULL) {
    warn("Peak calling: failed to iterate over '%s'.", seq);
    return;
  }
  bam1_t *aln = bam_init1();
  hts_pos_t qend;
  while (sam_itr_next(bam, itr, aln) >= 0) {
    if (!quaqc_read_passes(aln, seq, params, &qend, NULL)) continue;
    ARR_PUSH(*cuts, *n_cuts, *m_cuts, quaqc_insertion_site(aln, qend, seqlen, params));
  }
  bam_destroy1(aln);
  sam_itr_destroy(itr);
}

// Drop cuts with an empty extension window and sort the rest; returns the count.
static int64_t prepare_cuts(hts_pos_t *cuts, const int64_t n_cuts, hts_pos_t *tmp,
    const hts_pos_t seqlen, const params_t *params) {
  const hts_pos_t ext = params->peaks_extsize, hext = ext / 2;
  int64_t n = 0;
  for (int64_t k = 0; k < n_cuts; k++) {
    if (ev_pile_end(cuts[k], hext, ext, seqlen) > ev_pile_beg(cuts[k], hext)) cuts[n++] = cuts[k];
  }
  radix_sort_pos(cuts, tmp, n);
  return n;
}

// Called for each segment [a, b) with pscore >= p_floor.
typedef void (*seg_fn)(void *ctx, const hts_pos_t a, const hts_pos_t b,
    const int64_t pile, const double lambda, const double ps);

// Sweep one chromosome's sorted cuts, scoring each constant-pileup segment.
static void sweep_chrom(const hts_pos_t *cuts, const int64_t n, const hts_pos_t seqlen,
    const params_t *params, const double lambda_bg, const double p_floor,
    khash_t(pscore) *cache, seg_fn fn, void *ctx) {

  const hts_pos_t ext  = params->peaks_extsize;
  const hts_pos_t hext = ext / 2;
  const hts_pos_t L    = params->peaks_llocal;
  const hts_pos_t hL   = L / 2;

  // Sweep the pileup and llocal breakpoints; both counts are constant within
  // each [a, b). As in MACS3's no-control path, lambda uses llocal only.
  int64_t ip = 0, jp = 0, il = 0, jl = 0;   // pileup beg/end, llocal beg/end
  int64_t pile = 0, winc_l = 0;
  hts_pos_t a = 0;
  while (jp < n || jl < n) {
    hts_pos_t b = -1;
    if (ip < n) b = ev_pile_beg(cuts[ip], hext);
    if (jp < n) { hts_pos_t x = ev_pile_end(cuts[jp], hext, ext, seqlen); if (b < 0 || x < b) b = x; }
    if (il < n) { hts_pos_t x = ev_lloc_beg(cuts[il], hL);                if (b < 0 || x < b) b = x; }
    if (jl < n) { hts_pos_t x = ev_lloc_end(cuts[jl], hL, seqlen);        if (b < 0 || x < b) b = x; }

    if (b > a && pile > 0) {
      // Scale the llocal cut density to the extension-window unit, clamped
      // to the in-bounds window size, and take the strongest background.
      double lambda = lambda_bg;
      hts_pos_t llo = a - hL; if (llo < 0) llo = 0;
      hts_pos_t lhi = a + hL; if (lhi > seqlen) lhi = seqlen;
      double lsize = (double) (lhi - llo); if (lsize < 1.0) lsize = 1.0;
      double lam_l = (double) winc_l * (double) ext / lsize;
      if (lam_l > lambda) lambda = lam_l;

      double ps;
      uint64_t key = UINT64_MAX;
      if (pile <= INT32_MAX && winc_l < (int64_t) PSCORE_KEY_BG) {
        if (lam_l <= lambda_bg) key = ((uint64_t) pile << 32) | PSCORE_KEY_BG;
        else if (lhi - llo == 2 * hL) key = ((uint64_t) pile << 32) | (uint64_t) winc_l;
      }
      khint_t it = key == UINT64_MAX ? kh_end(cache) : kh_get(pscore, cache, (khint64_t) key);
      if (it != kh_end(cache)) {
        ps = kh_val(cache, it);
      } else {
        ps = poisson_log10p(pile, lambda);
        if (key != UINT64_MAX && kh_size(cache) < PSCORE_CACHE_MAX) {
          int absent;
          it = kh_put(pscore, cache, (khint64_t) key, &absent);
          if (absent >= 0) kh_val(cache, it) = ps;
        }
      }
      if (ps >= p_floor) fn(ctx, a, b, pile, lambda, ps);
    }

    // advance all events sharing position b
    while (ip < n && ev_pile_beg(cuts[ip], hext) == b)              { pile++;   ip++; }
    while (jp < n && ev_pile_end(cuts[jp], hext, ext, seqlen) == b) { pile--;   jp++; }
    while (il < n && ev_lloc_beg(cuts[il], hL) == b)                { winc_l++; il++; }
    while (jl < n && ev_lloc_end(cuts[jl], hL, seqlen) == b)        { winc_l--; jl++; }
    a = b;
  }
}

// --- Benjamini-Hochberg over distinct pscores ------------------------------------

// Retained bp per distinct pscore (keyed by the double's bits), then pscore -> qscore.
static inline uint64_t ps_key(const double ps) { uint64_t k; memcpy(&k, &ps, sizeof(k)); return k; }

static void bh_add_seg(void *ctx, const hts_pos_t a, const hts_pos_t b,
    const int64_t pile, const double lambda, const double ps) {
  (void) pile; (void) lambda;
  khash_t(pscore) *bp = ctx;   // value holds a bp count, stored as a double
  int absent;
  khint_t it = kh_put(pscore, bp, (khint64_t) ps_key(ps), &absent);
  if (absent) kh_val(bp, it) = 0.0;
  kh_val(bp, it) += (double) (b - a);
}

typedef struct { double ps, bp; } ps_bp_t;

static int cmp_ps_bp_desc(const void *x, const void *y) {
  const double a = ((const ps_bp_t *) x)->ps, b = ((const ps_bp_t *) y)->ps;
  return a < b ? 1 : (a > b ? -1 : 0);
}

// Turn the bp-per-pscore table into a pscore -> qscore table, in place. As in
// MACS3, each distinct pscore is ranked at 1 + the bp scored above it.
static void bh_table(khash_t(pscore) *t, const double g_eff) {
  const int64_t n = kh_size(t);
  if (n == 0) return;
  ps_bp_t *v = alloc((size_t) n * sizeof(ps_bp_t));
  int64_t i = 0;
  for (khint_t it = kh_begin(t); it != kh_end(t); it++) {
    if (!kh_exist(t, it)) continue;
    uint64_t k = kh_key(t, it); double ps; memcpy(&ps, &k, sizeof(ps));
    v[i].ps = ps; v[i].bp = kh_val(t, it); i++;
  }
  qsort(v, n, sizeof(ps_bp_t), cmp_ps_bp_desc);
  double above = 0.0, prev_q = PEAKS_MAX_LOG10;
  for (i = 0; i < n; i++) {
    double q = v[i].ps + log10((above + 1.0) / g_eff);
    if (q > prev_q) q = prev_q;
    if (q < 0.0) q = 0.0;
    prev_q = q;
    above += v[i].bp;
    kh_val(t, kh_get(pscore, t, (khint64_t) ps_key(v[i].ps))) = q;
  }
  free(v);
}

// --- narrowPeak emission ---------------------------------------------------------

// Strip directory + a trailing .bam/.cram for the peak name prefix.
static void sample_label(const char *fn, char *out, size_t outsz) {
  const char *base = strrchr(fn, '/');
  base = base ? base + 1 : fn;
  size_t len = strlen(base);
  static const char *sfx[] = { ".cram", ".bam", ".tsv.gz", ".tsv.bgz", ".tsv" };
  for (size_t i = 0; i < sizeof(sfx) / sizeof(sfx[0]); i++) {
    const size_t n = strlen(sfx[i]);
    if (len > n && strcasecmp(base + len - n, sfx[i]) == 0) {
      len -= n;
      break;
    }
  }
  if (len >= outsz) len = outsz - 1;
  memcpy(out, base, len);
  out[len] = '\0';
}

// First segment in [s, chr_end) ending after pos (segments are disjoint and sorted).
static inline int64_t seg_first_overlap(const seg_t *segs, int64_t s,
    int64_t chr_end, const hts_pos_t pos) {
  while (s < chr_end) {
    const int64_t m = s + (chr_end - s) / 2;
    if (segs[m].end <= pos) s = m + 1; else chr_end = m;
  }
  return s;
}

// Forward declaration: emit a single peak (no sub-splitting).
static void emit_peak(BGZF *pk_f, bam_hdr_t *hdr, const int tid,
    const char *label, const seg_t *segs, const int64_t s,
    const int64_t chr_end, const hts_pos_t *cuts, const int64_t n_cuts,
    const hts_pos_t pbeg, const hts_pos_t pend,
    const hts_pos_t min_len, int64_t *n_peaks, int64_t *rip, int64_t *peak_bp);

// Split a peak at the valley between adjacent pileup maxima when
// valley < split_prom * min(left, right); split_prom <= 0 disables it.
static void emit_peak_split(BGZF *pk_f, bam_hdr_t *hdr, const int tid,
    const char *label, const seg_t *segs, const int64_t s,
    const int64_t chr_end, const hts_pos_t *cuts, const int64_t n_cuts,
    const hts_pos_t pbeg, const hts_pos_t pend,
    const hts_pos_t min_len, const double split_prom, split_scratch_t *sc,
    int64_t *n_peaks, int64_t *rip, int64_t *peak_bp) {

  // Too short to give two subpeaks of min_len.
  if (split_prom <= 0.0 || pend - pbeg < 2 * min_len) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cuts, n_cuts,
        pbeg, pend, min_len, n_peaks, rip, peak_bp);
    return;
  }

  // Index the retained segments that overlap [pbeg, pend), in order.
  int64_t n_parts = 0;
  for (int64_t t = seg_first_overlap(segs, s, chr_end, pbeg);
       t < chr_end && segs[t].beg < pend; t++) {
    n_parts++;
  }
  if (n_parts < 3) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cuts, n_cuts,
        pbeg, pend, min_len, n_peaks, rip, peak_bp);
    return;
  }
  scratch_reserve(sc, n_parts, n_parts);    // upper-bound nmax by n_parts
  int64_t *idx = sc->idx;
  int64_t ni = 0;
  for (int64_t t = seg_first_overlap(segs, s, chr_end, pbeg);
       t < chr_end && segs[t].beg < pend; t++) {
    idx[ni++] = t;
  }

  // All local maxima (plateaus included); the pass below keeps prominent ones.
  int64_t *maxima = sc->maxima;
  int64_t nmax = 0;
  for (int64_t i = 0; i < n_parts; i++) {
    int64_t pi = segs[idx[i]].pileup;
    bool is_max = true;
    if (i > 0           && segs[idx[i - 1]].pileup >  pi) is_max = false;
    if (i < n_parts - 1 && segs[idx[i + 1]].pileup >= pi) is_max = false;
    if (is_max) maxima[nmax++] = i;
  }
  if (nmax < 2) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cuts, n_cuts,
        pbeg, pend, min_len, n_peaks, rip, peak_bp);
    return;
  }

  // Drop the least prominent maximum until none remain below split_prom.
  // Alive maxima form a linked list; valley_p/valley_e cache the lowest
  // segment between neighbours (valley_e becomes the split position).
  int64_t   *valley_p = sc->valley_p;
  hts_pos_t *valley_e = sc->valley_e;
  int64_t   *prev_l   = sc->prev_l;
  int64_t   *next_l   = sc->next_l;
  int8_t    *alive    = sc->alive;
  heap_t    *heap     = sc->heap;
  int64_t    heap_n   = 0;

  // Compute initial valleys, link list, alive flags, and seed the heap.
  for (int64_t m = 0; m + 1 < nmax; m++) {
    int64_t a = maxima[m], b = maxima[m + 1];
    int64_t v_p = segs[idx[a + 1]].pileup;
    hts_pos_t v_e = segs[idx[a + 1]].end;
    for (int64_t v = a + 2; v < b; v++) {
      if (segs[idx[v]].pileup < v_p) {
        v_p = segs[idx[v]].pileup;
        v_e = segs[idx[v]].end;
      }
    }
    valley_p[m] = v_p;
    valley_e[m] = v_e;
  }
  for (int64_t m = 0; m < nmax; m++) {
    prev_l[m] = m - 1;
    next_l[m] = (m + 1 < nmax) ? m + 1 : -1;
    alive[m]  = 1;
  }
  int64_t head = 0;
  for (int64_t m = 0; m + 1 < nmax; m++) {
    int64_t pa = segs[idx[maxima[m]]].pileup;
    int64_t pb = segs[idx[maxima[m + 1]]].pileup;
    int64_t lo = pa < pb ? pa : pb;
    double  r  = lo > 0 ? (double) valley_p[m] / (double) lo : 1.0;
    heap_t  e  = { r, m, m + 1 };
    heap_push(heap, &heap_n, e);
  }

  // Pop the worst pair, skipping stale entries.
  for (;;) {
    heap_t top;
    bool found = false;
    while (heap_pop_top(heap, &heap_n, &top)) {
      // Validity: both endpoints still alive AND still adjacent.
      if (!alive[top.m] || !alive[top.n])  continue;
      if (next_l[top.m] != top.n)          continue;
      found = true; break;
    }
    if (!found)                 break;     // only one alive left
    if (top.r < split_prom)     break;     // every remaining valley is deep enough

    int64_t worst_m = top.m, n = top.n;
    int64_t pa = segs[idx[maxima[worst_m]]].pileup;
    int64_t pb = segs[idx[maxima[n]]].pileup;
    int64_t dropped = (pa <= pb) ? worst_m : n;
    int64_t p = prev_l[dropped], q = next_l[dropped];
    alive[dropped] = 0;
    if (p >= 0) next_l[p] = q; else head = q;
    if (q >= 0) prev_l[q] = p;
    if (p >= 0 && q >= 0) {
      int64_t pile_dropped = segs[idx[maxima[dropped]]].pileup;
      int64_t nv_p = valley_p[p];
      hts_pos_t nv_e = valley_e[p];
      if (pile_dropped < nv_p) {
        nv_p = pile_dropped; nv_e = segs[idx[maxima[dropped]]].end;
      }
      if (valley_p[dropped] < nv_p) {
        nv_p = valley_p[dropped]; nv_e = valley_e[dropped];
      }
      valley_p[p] = nv_p; valley_e[p] = nv_e;
      // Push the new adjacent pair (p, q) onto the heap.
      int64_t ppa = segs[idx[maxima[p]]].pileup;
      int64_t ppb = segs[idx[maxima[q]]].pileup;
      int64_t plo = ppa < ppb ? ppa : ppb;
      double  pr  = plo > 0 ? (double) valley_p[p] / (double) plo : 1.0;
      heap_t  pe  = { pr, p, q };
      heap_push(heap, &heap_n, pe);
    }
  }

  // One split at the cached valley of each surviving adjacent pair.
  hts_pos_t *splits = sc->splits;
  int64_t nsplit = 0;
  for (int64_t m = head; m >= 0 && next_l[m] >= 0; m = next_l[m]) {
    splits[nsplit++] = valley_e[m];
  }

  if (nsplit == 0) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cuts, n_cuts,
        pbeg, pend, min_len, n_peaks, rip, peak_bp);
    return;
  }

  hts_pos_t cur = pbeg;
  for (int64_t m = 0; m < nsplit; m++) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cuts, n_cuts,
        cur, splits[m], min_len, n_peaks, rip, peak_bp);
    cur = splits[m];
  }
  emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cuts, n_cuts,
      cur, pend, min_len, n_peaks, rip, peak_bp);
}

// Emit peak [pbeg, pend) unless shorter than min_len. Summit and scores come
// from its highest-pileup segment, reads-in-peak from the cuts inside it.
static void emit_peak(BGZF *pk_f, bam_hdr_t *hdr, const int tid,
    const char *label, const seg_t *segs, const int64_t s,
    const int64_t chr_end, const hts_pos_t *cuts, const int64_t n_cuts,
    const hts_pos_t pbeg, const hts_pos_t pend,
    const hts_pos_t min_len, int64_t *n_peaks, int64_t *rip, int64_t *peak_bp) {
  if (pend - pbeg < min_len) return;
  int64_t best = -1;
  for (int64_t t = seg_first_overlap(segs, s, chr_end, pbeg);
       t < chr_end && segs[t].beg < pend; t++) {
    if (best < 0 || segs[t].pileup > segs[best].pileup) best = t;
  }
  if (best < 0) return;
  const int64_t praw = cuts_in(cuts, n_cuts, pbeg, pend);
  hts_pos_t summit = (segs[best].beg + segs[best].end) / 2;
  if (summit < pbeg) summit = pbeg;
  if (summit >= pend) summit = pend - 1;
  double fold = ((double) segs[best].pileup + 1.0) / (segs[best].lambda + 1.0);
  int score = (int) lround(segs[best].qscore * 10.0);
  if (score > 1000) score = 1000;
  if (score < 0) score = 0;
  (*n_peaks)++;
  *rip += praw;
  *peak_bp += pend - pbeg;
  bgzf_printf(pk_f,
      "%s\t%"PRId64"\t%"PRId64"\t%s_peak_%"PRId64"\t%d\t.\t%.5f\t%.5f\t%.5f\t%"PRId64"\n",
      hdr->target_name[tid], (int64_t) pbeg, (int64_t) pend, label, *n_peaks,
      score, fold, segs[best].pscore, segs[best].qscore,
      (int64_t) (summit - pbeg));
}

// --- streaming emission ----------------------------------------------------------

typedef struct {
  BGZF *pk_f, *qs_f;
  bam_hdr_t *hdr;
  int tid;
  const char *label;
  khash_t(pscore) *qtab;
  const hts_pos_t *cuts; int64_t n_cuts;
  double q_cut, split_prom;
  hts_pos_t max_gap, min_len;
  split_scratch_t *sc;
  int64_t *n_peaks, *rip, *peak_bp;
  hts_pos_t run_beg, run_end; double run_q;   // qscore track run
  hts_pos_t cur_beg, cur_end;                 // peak being built
  seg_t *buf; int64_t buf_n, buf_m;           // retained segments since cur_beg
} emit_t;

static void emit_qs_run(emit_t *e) {
  if (e->run_beg >= 0) {
    bgzf_printf(e->qs_f, "%s\t%"PRId64"\t%"PRId64"\t%.5f\n",
        e->hdr->target_name[e->tid], (int64_t) e->run_beg, (int64_t) e->run_end, e->run_q);
    e->run_beg = -1;
  }
}

static void emit_cur_peak(emit_t *e) {
  if (e->cur_beg < 0) return;
  emit_peak_split(e->pk_f, e->hdr, e->tid, e->label, e->buf, 0, e->buf_n,
      e->cuts, e->n_cuts, e->cur_beg, e->cur_end, e->min_len, e->split_prom,
      e->sc, e->n_peaks, e->rip, e->peak_bp);
  e->cur_beg = e->cur_end = -1;
  e->buf_n = 0;
}

static void emit_seg(void *ctx, const hts_pos_t a, const hts_pos_t b,
    const int64_t pile, const double lambda, const double ps) {
  emit_t *e = ctx;
  const double q = kh_val(e->qtab, kh_get(pscore, e->qtab, (khint64_t) ps_key(ps)));

  if (e->qs_f != NULL) {
    if (q <= 0.0) {
      emit_qs_run(e);
    } else if (e->run_beg >= 0 && a == e->run_end && q == e->run_q) {
      e->run_end = b;
    } else {
      emit_qs_run(e);
      e->run_beg = a; e->run_end = b; e->run_q = q;
    }
  }

  // Nothing after cur_end + max_gap can join the current peak.
  if (e->cur_beg >= 0 && a - e->cur_end > e->max_gap) emit_cur_peak(e);
  if (q >= e->q_cut) {
    if (e->cur_beg < 0) e->cur_beg = a;
    if (b > e->cur_end) e->cur_end = b;
  } else if (e->cur_beg < 0) {
    return;
  }
  seg_t sg;
  sg.tid = e->tid; sg.beg = a; sg.end = b;
  sg.pileup = pile; sg.lambda = lambda; sg.pscore = ps; sg.qscore = q;
  ARR_PUSH(e->buf, e->buf_n, e->buf_m, sg);
}

// --- driver ----------------------------------------------------------------------

// Empty outputs for a sample with nothing to call, so no stale file is left.
static void write_empty_peaks(const char *fn, const params_t *params) {
  BGZF *f = init_peaks_f(fn, params);
  if (f != NULL && bgzf_close(f) < 0)
    warn("Failed to close narrowPeak file for '%s'.", fn);
  if (params->peaks_qscore) {
    f = init_qscore_f(fn, params);
    if (f != NULL && bgzf_close(f) < 0)
      warn("Failed to close qscore file for '%s'.", fn);
  }
}

void quaqc_call_peaks(const char *fn, htsFile *bam, bam_hdr_t *hdr, results_t *results,
    const params_t *params, bool auto_frip, peak_cuts_t *pc) {

  if (results->nucl == NULL || results->nuc_act <= 0) {
    warn("Peak calling skipped for '%s': no usable nuclear sequence.", fn);
    write_empty_peaks(fn, params);
    return;
  }

  const int64_t n_ins = results->nucl->filt_n;       // one insertion per passing read
  // Genome size for lambda_bg and BH: --peaks-gsize, else the effective
  // nuclear size (after -t/-b).
  const bool   g_user = params->peaks_gsize > 0;
  const double g_eff  = g_user
    ? (double) params->peaks_gsize : (double) results->nuc_act;
  if (n_ins == 0 || g_eff < 1.0) {
    msg("Peak calling: no passing nuclear reads for '%s'.\n", fn);
    write_empty_peaks(fn, params);
    return;
  }

  const double lambda_bg = (double) n_ins * (double) params->peaks_extsize / g_eff;
  const double qval      = params->peaks_qval;
  const double q_cut     = -log10(qval);
  const double p_floor   = q_cut;                    // qscore <= pscore

  hts_pos_t min_len = params->peaks_min_len > 0
    ? params->peaks_min_len : params->peaks_extsize;
  // A tight default gap (1) matches macs3 callpeak's merging closely.
  hts_pos_t max_gap = params->peaks_max_gap;
  if (max_gap < 0) {
    max_gap = DEFAULT_PEAKS_MAX_GAP;
  }

  msg("Calling peaks for '%s' (%s genome=%.0f bp, lambda_bg=%.4g, "
      "ext=%d, llocal=%d, q<=%.3g)...\n", fn,
      g_user ? "user-set" : "effective nuclear", g_eff, lambda_bg,
      params->peaks_extsize, params->peaks_llocal, qval);

  // Pass B, two sweeps per nuclear chromosome (header order): the first
  // tallies bp per pscore for BH, the second emits peaks as they are found.
  hts_pos_t *cuts = NULL, *tmp = NULL; int64_t m_cuts = 0, m_tmp = 0;
  khash_t(pscore) *cache = kh_init(pscore);
  khash_t(pscore) *qtab  = kh_init(pscore);
  int64_t n_peaks = 0, rip = 0, peak_bp = 0;
  bool failed = false;

  for (int sweep = 0; sweep < 2; sweep++) {
    BGZF *pk_f = NULL, *qs_f = NULL;
    char label[256];
    split_scratch_t sc; scratch_init(&sc);
    emit_t e;
    memset(&e, 0, sizeof(e));
    if (sweep == 1) {
      bh_table(qtab, g_eff);
      pk_f = init_peaks_f(fn, params);
      if (pk_f == NULL) {   // NULL only under -c/--continue
        failed = true;
        break;
      }
      qs_f = params->peaks_qscore ? init_qscore_f(fn, params) : NULL;
      sample_label(fn, label, sizeof(label));
      e.pk_f = pk_f; e.qs_f = qs_f; e.hdr = hdr; e.label = label; e.qtab = qtab;
      e.q_cut = q_cut; e.split_prom = params->peaks_split_prom;
      e.max_gap = max_gap; e.min_len = min_len; e.sc = &sc;
      e.n_peaks = &n_peaks; e.rip = &rip; e.peak_bp = &peak_bp;
    }

    stats_t *st = results->seqs;
    for (int tid = 0; tid < hdr->n_targets && st != NULL; tid++, st = st->next) {
      if (st->type != SEQ_NUCL || st->actual <= 0) continue;
      const hts_pos_t seqlen = (hts_pos_t) hdr->target_len[tid];
      const bool have = pc != NULL && pc->stored[tid];
      int64_t n_cuts = 0;
      if (have) {
        n_cuts = pc->n[tid];
        if (n_cuts > m_cuts) {
          free(cuts);
          m_cuts = n_cuts;
          cuts = alloc((size_t) m_cuts * sizeof(hts_pos_t));
        }
        for (int64_t k = 0; k < n_cuts; k++) cuts[k] = (hts_pos_t) pc->cuts[tid][k];
      } else if (bam != NULL) {
        collect_cuts_reread(bam, hdr, tid, seqlen, params, &cuts, &n_cuts, &m_cuts);
      }
      if (n_cuts > m_tmp) {
        free(tmp);
        m_tmp = m_cuts;
        tmp = alloc((size_t) m_tmp * sizeof(hts_pos_t));
      }
      // Stored cuts are written back sorted after the first sweep.
      if (!have || sweep == 0) n_cuts = prepare_cuts(cuts, n_cuts, tmp, seqlen, params);
      if (have && sweep == 0) {
        for (int64_t k = 0; k < n_cuts; k++) pc->cuts[tid][k] = (uint32_t) cuts[k];
        pc->n[tid] = n_cuts;
      }

      if (sweep == 0) {
        sweep_chrom(cuts, n_cuts, seqlen, params, lambda_bg, p_floor, cache, bh_add_seg, qtab);
      } else {
        e.tid = tid; e.cuts = cuts; e.n_cuts = n_cuts;
        e.run_beg = e.cur_beg = e.cur_end = -1;
        sweep_chrom(cuts, n_cuts, seqlen, params, lambda_bg, p_floor, cache, emit_seg, &e);
        if (qs_f != NULL) emit_qs_run(&e);
        emit_cur_peak(&e);
        if (have) peak_cuts_free_tid(pc, tid);
      }
    }

    if (sweep == 1) {
      free(e.buf);
      scratch_free(&sc);
      if (pk_f != NULL && bgzf_close(pk_f) < 0)
        warn("Failed to close narrowPeak file for '%s'.", fn);
      if (qs_f != NULL && bgzf_close(qs_f) < 0)
        warn("Failed to close qscore file for '%s'.", fn);
    }
  }
  free(cuts); free(tmp);
  kh_destroy(pscore, cache);
  kh_destroy(pscore, qtab);
  if (failed) return;

  results->peaks_called = n_peaks;
  msg("|--> Called %"PRId64" peak%s for '%s'.\n",
      n_peaks, n_peaks == 1 ? "" : "s", fn);

  if (auto_frip) {
    results->nucl->rip_n       = rip;
    results->nucl->peaks_n     = (int) (n_peaks > INT_MAX ? INT_MAX : n_peaks);
    results->nucl->peak_total  = peak_bp;   // both used by the report/JSON
    results->nucl->peaks_total = peak_bp;
    results->nucl->frip = results->nucl->filt_n > 0
      ? (double) rip / (double) results->nucl->filt_n : 0.0;
    results->peaks_auto = true;
  }
}
