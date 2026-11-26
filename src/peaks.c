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

// MACS3-style no-control peak calling (Pass B). See peaks.h for the contract
// and quaqc-is-a-c-based-linked-river.md for the algorithm/architecture notes.
//
// Pass A (the QC stream in bam.c) records each passing nuclear read's insertion
// site; with --low-mem we instead re-read the nuclear chromosomes one at a
// time. Here we build a Tn5-insertion pileup with a fixed extension window,
// estimate a local Poisson
// lambda from a large (llocal) window, score every breakpoint segment, keep
// only the sparse segments above the p-value floor implied by the q cutoff
// (qscore <= pscore, so anything callable at q<=qval already has
// pscore >= -log10(qval)), then apply a genome-wide Benjamini-Hochberg q-value
// over just those retained segments (N = effective genome size) and call peaks.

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
  int64_t   raw;       // # insertion sites with cut in [beg, end)
  double    lambda;
  double    pscore;    // -log10 p
  double    qscore;    // filled after Benjamini-Hochberg
} seg_t;

// Lazy-max-heap entry on the topographic-prominence ratio.
typedef struct { double r; int64_t m, n; } heap_t;

// Reusable per-thread scratch for emit_peak_split, allocated once per sample
// in quaqc_call_peaks and grown on demand to the largest peak seen. Saves
// ~7 alloc()s per called peak.
typedef struct {
  // sized to the peak's n_parts (parts overlapping the peak interval).
  int64_t   *idx, *maxima;
  int64_t   cap_parts;
  // sized to the peak's nmax (number of local-max candidates).
  int64_t   *valley_p, *prev_l, *next_l;
  hts_pos_t *valley_e, *splits;
  int8_t    *alive;
  int64_t   cap_max;
  // max-heap of {ratio, m, n} for worst-pair selection. Lazy entries are
  // validated against alive[]/next_l[] on pop. Capacity needs to hold the
  // initial nmax-1 pairs plus up to nmax pushes during the loop.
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

// Grow scratch buffers to hold at least `n_parts` part-sized and `nmax`
// maxima-sized entries (and 2*nmax heap entries). Each underlying array
// grows by power-of-two so total reallocation cost across a sample is
// O(log peak_size). The caps are tracked separately because nmax << n_parts
// in general and heap capacity needs ~2x of nmax.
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

// --- comparators -----------------------------------------------------------------

static int cmp_seg_pscore_desc(const void *a, const void *b) {
  double x = ((const seg_t *) a)->pscore, y = ((const seg_t *) b)->pscore;
  return x < y ? 1 : (x > y ? -1 : 0);
}

static int cmp_seg_genomic(const void *a, const void *b) {
  const seg_t *x = a, *y = b;
  if (x->tid != y->tid) return x->tid < y->tid ? -1 : 1;
  return x->beg < y->beg ? -1 : (x->beg > y->beg ? 1 : 0);
}

// --- stats ----------------------------------------------------------------------

// P(X >= k | Poisson(lambda)) == regularized lower incomplete gamma P(k, lambda)
// == kf_gammap(k, lambda). Returned as -log10, clamped for numerical safety.
//
// kf_gammap evaluates in linear space and underflows to exactly 0.0 once the
// true probability drops below ~1e-308 (the smallest representable positive
// double). To avoid the discontinuous cliff at that boundary -- which would
// otherwise show up as a sudden jump to PEAKS_MAX_LOG10 in the qscore track on
// strong peaks -- we fall back to a log-space approximation when kf_gammap
// underflows. For k >> lambda the Poisson upper tail is dominated by its
// first term, so log P(X >= k | lambda) ~ -lambda + k ln(lambda) - lgamma(k+1)
// (the omitted higher-order terms add at most ~ln(1/(1 - lambda/(k+1))), which
// is negligible in the underflow regime).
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
  // p underflowed to 0 in double precision: use the dominant-term log
  // expression directly. v_nat = -ln P(X>=k|lambda) ~ lambda - k ln(lambda)
  //                                                  + lgamma(k+1).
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

// Sweep event positions, each monotone in the cut site.
static inline hts_pos_t ev_pile_beg(const hts_pos_t c, const hts_pos_t hext) {
  return c - hext < 0 ? 0 : c - hext;
}
static inline hts_pos_t ev_pile_end(const hts_pos_t c, const hts_pos_t hext,
    const hts_pos_t ext, const hts_pos_t seqlen) {
  const hts_pos_t e = ev_pile_beg(c, hext) + ext;
  return e > seqlen ? seqlen : e;
}
static inline hts_pos_t ev_lloc_beg(const hts_pos_t c, const hts_pos_t hL) {
  return c - hL < 0 ? 0 : c - hL;
}
static inline hts_pos_t ev_lloc_end(const hts_pos_t c, const hts_pos_t hL, const hts_pos_t seqlen) {
  return c + hL > seqlen ? seqlen : c + hL;
}

// --- insertion sites from Pass A -------------------------------------------------

// Stored as 32-bit positions; longer chromosomes are not stored (n_targets
// entries with cuts == NULL and stored == false) and get re-read instead.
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

// Score one chromosome from its unsorted cut sites (cuts is overwritten).
static void score_chrom(const int tid, const hts_pos_t seqlen,
    const params_t *params, const double lambda_bg, const double p_floor,
    hts_pos_t *cuts, int64_t n_cuts, hts_pos_t *tmp, khash_t(pscore) *cache,
    seg_t **segs, int64_t *segs_n, int64_t *segs_m) {

  const hts_pos_t ext  = params->peaks_extsize;
  const hts_pos_t hext = ext / 2;
  const hts_pos_t L    = params->peaks_llocal;
  const hts_pos_t hL   = L / 2;

  // Drop cuts with an empty extension window.
  int64_t n = 0;
  for (int64_t k = 0; k < n_cuts; k++) {
    if (ev_pile_end(cuts[k], hext, ext, seqlen) > ev_pile_beg(cuts[k], hext)) cuts[n++] = cuts[k];
  }
  if (n == 0) return;
  radix_sort_pos(cuts, tmp, n);

  // Sweep the union of the pileup- and llocal-window breakpoints. Within each
  // [a, b) segment the extension pileup and the local cut count are constant,
  // so the Poisson score is constant too. The local lambda is the max of the
  // genome-wide rate and the llocal density. This matches MACS3's no-control
  // path (PeakDetect.py __call_peaks_wo_control: "slocal and d-size local bias
  // are not calculated"; it uses llocal only).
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

      if (ps >= p_floor) {
        seg_t sg;
        sg.tid = tid; sg.beg = a; sg.end = b;
        sg.pileup = pile; sg.lambda = lambda; sg.pscore = ps; sg.qscore = 0.0;
        sg.raw = cuts_in(cuts, n, a, b);
        ARR_PUSH(*segs, *segs_n, *segs_m, sg);
      }
    }

    // advance all events sharing position b
    while (ip < n && ev_pile_beg(cuts[ip], hext) == b)              { pile++;   ip++; }
    while (jp < n && ev_pile_end(cuts[jp], hext, ext, seqlen) == b) { pile--;   jp++; }
    while (il < n && ev_lloc_beg(cuts[il], hL) == b)                { winc_l++; il++; }
    while (jl < n && ev_lloc_end(cuts[jl], hL, seqlen) == b)        { winc_l--; jl++; }
    a = b;
  }
}

// --- narrowPeak emission ---------------------------------------------------------

// Strip directory + a trailing .bam/.cram for the peak name prefix.
static void sample_label(const char *fn, char *out, size_t outsz) {
  const char *base = strrchr(fn, '/');
  base = base ? base + 1 : fn;
  size_t len = strlen(base);
  if (len > 4 && strcasecmp(base + len - 4, ".bam") == 0) len -= 4;
  else if (len > 5 && strcasecmp(base + len - 5, ".cram") == 0) len -= 5;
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
    const int64_t chr_end, const hts_pos_t pbeg, const hts_pos_t pend,
    const hts_pos_t min_len, int64_t *n_peaks, int64_t *rip, int64_t *peak_bp);

// Subpeak splitting via topographic prominence. When split_prom > 0, walk the
// constituent retained segments inside [pbeg, pend) (in genomic order), find
// local-maximum pileup segments, and split the peak at the lowest-pileup
// "valley" segment between two adjacent maxima whenever
//     valley.pileup < split_prom * min(maxL.pileup, maxR.pileup).
// Each resulting sub-range is then emitted through emit_peak (which still
// applies the min_len floor independently per subpeak). split_prom <= 0
// disables splitting entirely (original single-peak behaviour).
static void emit_peak_split(BGZF *pk_f, bam_hdr_t *hdr, const int tid,
    const char *label, const seg_t *segs, const int64_t s,
    const int64_t chr_end, const hts_pos_t pbeg, const hts_pos_t pend,
    const hts_pos_t min_len, const double split_prom, split_scratch_t *sc,
    int64_t *n_peaks, int64_t *rip, int64_t *peak_bp) {

  // Trivial-peak short-circuit: a peak shorter than two min_len's cannot
  // yield two surviving subpeaks (each half would have to be < min_len and
  // would be dropped), so skip the splitter work entirely.
  if (split_prom <= 0.0 || pend - pbeg < 2 * min_len) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, pbeg, pend,
        min_len, n_peaks, rip, peak_bp);
    return;
  }

  // Index the retained segments that overlap [pbeg, pend), in order.
  int64_t n_parts = 0;
  for (int64_t t = seg_first_overlap(segs, s, chr_end, pbeg);
       t < chr_end && segs[t].beg < pend; t++) {
    n_parts++;
  }
  if (n_parts < 3) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, pbeg, pend,
        min_len, n_peaks, rip, peak_bp);
    return;
  }
  scratch_reserve(sc, n_parts, n_parts);    // upper-bound nmax by n_parts
  int64_t *idx = sc->idx;
  int64_t ni = 0;
  for (int64_t t = seg_first_overlap(segs, s, chr_end, pbeg);
       t < chr_end && segs[t].beg < pend; t++) {
    idx[ni++] = t;
  }

  // Local maxima (any strict-or-equal-pleateau local max in pileup). Pileup is
  // noisy at the breakpoint scale, so we collect every candidate here and use
  // an iterative noise-suppression pass below to keep only the prominent ones.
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
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, pbeg, pend,
        min_len, n_peaks, rip, peak_bp);
    return;
  }

  // Iterative topographic-prominence noise suppression.
  //
  // For each adjacent pair of alive maxima we cache: the pileup of the lowest
  // segment between them (`valley_p[m]`) and the genomic end of that segment
  // (`valley_e[m]`, used later as the split position). Maxima are linked in a
  // doubly-linked list so we can drop any one in O(1). When we drop a max j
  // between alive neighbours i and k, the new valley between i and k is
  // simply min(valley_p[i], pile[j], valley_p[j]) -- and the new valley_e is
  // whichever of the three sources actually attains that minimum. Finding the
  // least-prominent surviving pair is a single walk through the linked list.
  // Net cost is O(nmax^2) per peak instead of O(n_parts * nmax^2).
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

  // Pop the worst pair; lazily skip entries that have been merged-over by an
  // earlier drop. Each outer step is O(log nmax); total per peak is
  // O(nmax log nmax) -- a big win over the previous O(nmax^2) scan when many
  // breakpoint-ripple maxima are present.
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
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, pbeg, pend,
        min_len, n_peaks, rip, peak_bp);
    return;
  }

  hts_pos_t cur = pbeg;
  for (int64_t m = 0; m < nsplit; m++) {
    emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cur, splits[m],
        min_len, n_peaks, rip, peak_bp);
    cur = splits[m];
  }
  emit_peak(pk_f, hdr, tid, label, segs, s, chr_end, cur, pend,
      min_len, n_peaks, rip, peak_bp);
}

// Emit one merged peak [pbeg, pend) (within chromosome segs[s..chr_end)).
// Drops peaks shorter than min_len. Summit/scores come from the highest-pileup
// constituent segment; reads-in-peak counts insertions over fully-enclosed
// segments (qualifying or bridged).
static void emit_peak(BGZF *pk_f, bam_hdr_t *hdr, const int tid,
    const char *label, const seg_t *segs, const int64_t s,
    const int64_t chr_end, const hts_pos_t pbeg, const hts_pos_t pend,
    const hts_pos_t min_len, int64_t *n_peaks, int64_t *rip, int64_t *peak_bp) {
  if (pend - pbeg < min_len) return;
  int64_t best = -1, praw = 0;
  for (int64_t t = seg_first_overlap(segs, s, chr_end, pbeg);
       t < chr_end && segs[t].beg < pend; t++) {
    if (best < 0 || segs[t].pileup > segs[best].pileup) best = t;
    if (segs[t].beg >= pbeg && segs[t].end <= pend) praw += segs[t].raw;
  }
  if (best < 0) return;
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

// --- driver ----------------------------------------------------------------------

void quaqc_call_peaks(htsFile *bam, bam_hdr_t *hdr, results_t *results,
    const params_t *params, bool auto_frip, peak_cuts_t *pc) {

  if (results->nucl == NULL || results->nuc_act <= 0) {
    warn("Peak calling skipped for '%s': no usable nuclear sequence.", bam->fn);
    return;
  }

  const int64_t n_ins = results->nucl->filt_n;       // one insertion per passing read
  // Effective genome size (the N used for both lambda_bg and the
  // Benjamini-Hochberg correction). By default this is the effective nuclear
  // genome size reported by quaqc (results->nuc_act): the summed nuclear
  // chromosome sizes, accounting for --target-list / --blacklist and
  // excluding organelles. --peaks-gsize overrides it with a user-supplied
  // value (e.g. a mappable genome size, to match MACS3's -g).
  const bool   g_user = params->peaks_gsize > 0;
  const double g_eff  = g_user
    ? (double) params->peaks_gsize : (double) results->nuc_act;
  if (n_ins == 0 || g_eff < 1.0) {
    msg("Peak calling: no passing nuclear reads for '%s'.\n", bam->fn);
    return;
  }

  const double lambda_bg = (double) n_ins * (double) params->peaks_extsize / g_eff;
  const double qval      = params->peaks_qval;
  const double q_cut     = -log10(qval);
  const double p_floor   = q_cut;                    // qscore <= pscore

  hts_pos_t min_len = params->peaks_min_len > 0
    ? params->peaks_min_len : params->peaks_extsize;
  // max_gap default = DEFAULT_PEAKS_MAX_GAP (1 in 1.7). Tight merging gives
  // close MACS3 parity for BED-tag input; the extsize-based default used
  // earlier produced visibly more peak merging than macs3 callpeak.
  hts_pos_t max_gap = params->peaks_max_gap;
  if (max_gap < 0) {
    max_gap = DEFAULT_PEAKS_MAX_GAP;
  }

  msg("Calling peaks for '%s' (%s genome=%.0f bp, lambda_bg=%.4g, "
      "ext=%d, llocal=%d, q<=%.3g)...\n", bam->fn,
      g_user ? "user-set" : "effective nuclear", g_eff, lambda_bg,
      params->peaks_extsize, params->peaks_llocal, qval);

  // Pass B over nuclear chromosomes, in header order (= stats list order).
  seg_t *segs = NULL; int64_t segs_n = 0, segs_m = 0;
  hts_pos_t *cuts = NULL, *tmp = NULL; int64_t m_cuts = 0, m_tmp = 0;
  khash_t(pscore) *cache = kh_init(pscore);
  stats_t *st = results->seqs;
  for (int tid = 0; tid < hdr->n_targets && st != NULL; tid++, st = st->next) {
    if (st->type != SEQ_NUCL || st->actual <= 0) continue;
    const hts_pos_t seqlen = (hts_pos_t) hdr->target_len[tid];
    int64_t n_cuts = 0;
    if (pc != NULL && pc->stored[tid]) {
      n_cuts = pc->n[tid];
      if (n_cuts > m_cuts) {
        free(cuts);
        m_cuts = n_cuts;
        cuts = alloc((size_t) m_cuts * sizeof(hts_pos_t));
      }
      for (int64_t k = 0; k < n_cuts; k++) cuts[k] = (hts_pos_t) pc->cuts[tid][k];
      peak_cuts_free_tid(pc, tid);
    } else {
      collect_cuts_reread(bam, hdr, tid, seqlen, params, &cuts, &n_cuts, &m_cuts);
    }
    if (n_cuts > m_tmp) {
      free(tmp);
      m_tmp = m_cuts;
      tmp = alloc((size_t) m_tmp * sizeof(hts_pos_t));
    }
    score_chrom(tid, seqlen, params, lambda_bg, p_floor, cuts, n_cuts, tmp,
        cache, &segs, &segs_n, &segs_m);
  }
  free(cuts); free(tmp);
  kh_destroy(pscore, cache);

  // Genome-wide Benjamini-Hochberg over the retained (pscore >= floor) segments.
  // Every position callable at q<=qval has pscore>=floor, so these segments hold
  // all of the BH "rank" mass; N is the effective genome size.
  if (segs_n > 0) {
    qsort(segs, segs_n, sizeof(seg_t), cmp_seg_pscore_desc);
    int64_t rank = 0;
    double prev_q = PEAKS_MAX_LOG10;
    for (int64_t k = 0; k < segs_n; k++) {
      rank += segs[k].end - segs[k].beg;
      double q = segs[k].pscore + log10((double) rank / g_eff);
      if (q > prev_q) q = prev_q;       // monotone non-increasing
      if (q < 0.0) q = 0.0;
      segs[k].qscore = q;
      prev_q = q;
    }
    qsort(segs, segs_n, sizeof(seg_t), cmp_seg_genomic);
  }

  // Emit.
  BGZF *pk_f = init_peaks_f(bam->fn, params);
  BGZF *qs_f = params->peaks_qscore ? init_qscore_f(bam->fn, params) : NULL;
  char label[256];
  sample_label(bam->fn, label, sizeof(label));

  int64_t n_peaks = 0, rip = 0, peak_bp = 0;

  // One reusable scratch for the subpeak splitter across all peaks of this
  // sample (grows on demand). Eliminates ~7 per-peak alloc()s when splitting.
  split_scratch_t sc; scratch_init(&sc);

  // Per chromosome: emit the qscore track over retained segments, then form
  // peaks by merging qualifying (qscore>=q_cut) segments whose genomic gap is
  // <= max_gap, dropping any merged peak shorter than min_len.
  int64_t s = 0;
  while (s < segs_n) {
    int tid = segs[s].tid;
    int64_t chr_end = s;
    while (chr_end < segs_n && segs[chr_end].tid == tid) chr_end++;

    if (qs_f != NULL) {
      // Run-length encode adjacent retained segments that share the same
      // qscore (common where BH monotonicity clamps consecutive pscores to
      // an identical q, or where pileup+lambda are unchanged across a
      // breakpoint). One row per maximal constant-qscore run, matching the
      // semantics of the regular --bedGraph emitter in depth.c.
      hts_pos_t run_beg = -1, run_end = -1;
      double    run_q   = 0.0;
      for (int64_t k = s; k < chr_end; k++) {
        if (segs[k].qscore <= 0.0) {
          if (run_beg >= 0) {
            bgzf_printf(qs_f, "%s\t%"PRId64"\t%"PRId64"\t%.5f\n",
                hdr->target_name[tid], (int64_t) run_beg,
                (int64_t) run_end, run_q);
            run_beg = -1;
          }
          continue;
        }
        if (run_beg < 0) {
          run_beg = segs[k].beg; run_end = segs[k].end; run_q = segs[k].qscore;
        } else if (segs[k].beg == run_end && segs[k].qscore == run_q) {
          run_end = segs[k].end;
        } else {
          bgzf_printf(qs_f, "%s\t%"PRId64"\t%"PRId64"\t%.5f\n",
              hdr->target_name[tid], (int64_t) run_beg,
              (int64_t) run_end, run_q);
          run_beg = segs[k].beg; run_end = segs[k].end; run_q = segs[k].qscore;
        }
      }
      if (run_beg >= 0) {
        bgzf_printf(qs_f, "%s\t%"PRId64"\t%"PRId64"\t%.5f\n",
            hdr->target_name[tid], (int64_t) run_beg,
            (int64_t) run_end, run_q);
      }
    }

    hts_pos_t cur_beg = -1, cur_end = -1;
    for (int64_t k = s; k < chr_end; k++) {
      if (segs[k].qscore < q_cut) continue;             // not above cutoff
      if (cur_beg < 0) {
        cur_beg = segs[k].beg; cur_end = segs[k].end;
      } else if (segs[k].beg - cur_end <= max_gap) {    // bridge the gap
        if (segs[k].end > cur_end) cur_end = segs[k].end;
      } else {                                          // gap too large
        emit_peak_split(pk_f, hdr, tid, label, segs, s, chr_end,
            cur_beg, cur_end, min_len, params->peaks_split_prom, &sc,
            &n_peaks, &rip, &peak_bp);
        cur_beg = segs[k].beg; cur_end = segs[k].end;
      }
    }
    if (cur_beg >= 0) {
      emit_peak_split(pk_f, hdr, tid, label, segs, s, chr_end,
          cur_beg, cur_end, min_len, params->peaks_split_prom, &sc,
          &n_peaks, &rip, &peak_bp);
    }

    s = chr_end;
  }

  scratch_free(&sc);
  free(segs);
  if (pk_f != NULL && bgzf_close(pk_f) < 0)
    warn("Failed to close narrowPeak file for '%s'.", bam->fn);
  if (qs_f != NULL && bgzf_close(qs_f) < 0)
    warn("Failed to close qscore file for '%s'.", bam->fn);

  results->peaks_called = n_peaks;
  msg("|--> Called %"PRId64" peak%s for '%s'.\n",
      n_peaks, n_peaks == 1 ? "" : "s", bam->fn);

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
