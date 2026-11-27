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

#include <stdio.h>
#include <stdbool.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include <math.h>  // sqrt(), lround()
#include <limits.h>
#include <assert.h>
#include <string.h>  // memcpy()
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "bedidx.h"
#include "quaqc.h"
#include "hash.h"
#include "depth.h"
#include "output.h"
#include "peaks.h"
#include "bgzio.h"
#include "frags.h"
#include "htslib/khash.h"

// Chimeric reads: one primary fragment, the rest supplementary (0x800).
// Multi-mapped reads: one primary alignment, the rest secondary (0x100).

#define is_1st(x) (((x)->core.flag & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY)) == 0)
#define is_2nd(x) (((x)->core.flag & BAM_FSECONDARY) != 0)
#define is_sup(x) (((x)->core.flag & BAM_FSUPPLEMENTARY) != 0)
#define is_proper_mate(x) (((x)->core.flag & BAM_FPROPER_PAIR) != 0 && \
    ((x)->core.flag & BAM_FMUNMAP) == 0 && (x)->core.tid == (x)->core.mtid)
#define is_frag_r1(x) (((x)->core.flag & (BAM_FPROPER_PAIR|BAM_FREAD1)) == (BAM_FPROPER_PAIR|BAM_FREAD1))
#define is_pos_strand(x) (((x)->core.flag & BAM_FREVERSE) == 0)

// bed utilities ----------------------------------------------------------------------

static inline hts_pos_t actual_size(const char *seq, const hts_pos_t size, const params_t *params) {
  if (params->tlist != NULL) {
    return bed_total(params->tlist, seq, size);
  } else if (params->blist != NULL) {
    return size - bed_total(params->blist, seq, size);
  } else {
    return size;
  }
}

// tlist_c/blist_c come from bed_chr(); NULL means -t/-b was not given.
static inline bool whitelisted(const void *tlist_c, const bam1_t *aln, const hts_pos_t qend) {
  return tlist_c == NULL || bed_chr_overlap_within(tlist_c, aln->core.pos, qend);
}

static inline bool blacklisted(const void *blist_c, const bam1_t *aln, const hts_pos_t qend) {
  return blist_c != NULL && bed_chr_overlap(blist_c, aln->core.pos, qend);
}

// aln utilities ----------------------------------------------------------------------

static inline bool use_seq(const char *seq, void *tseqs) {
  return tseqs == NULL || str_hash_exists(tseqs, seq);
}

static inline bool frag_filter(const bam1_t *aln, const hts_pos_t qlen, const params_t *params) {
  const bool proper_mate = is_proper_mate(aln);
  const hts_pos_t flen = llabs(aln->core.isize);
  // Pass if: (1) is SE, or
  //          (2) is PE, has a passing frag size, no dovetailing, and a properly mapped mate (|-><-|), or
  //          (3) is PE and --use-nomate is set
  return
/*1*/ ((aln->core.flag & BAM_FPAIRED) == 0)       ||
/*2*/ (proper_mate
       && flen <= params->flen_max
       && flen >= params->flen_min
       && (params->use_dovetail || flen >= qlen)) ||
/*3*/ (!proper_mate && params->use_nomate)
  ;
}

static inline bool check_rg(const bam1_t *aln, const params_t *params) {
  uint8_t *rg_p = bam_aux_get(aln, params->rg_tag);
  if (rg_p == NULL) return false;
  char *rg = bam_aux2Z(rg_p);
  if (rg == NULL) return false;
  return str_hash_exists(params->trg, rg);
}

static inline bool use_rg(const bam1_t *aln, const params_t *params) {
  return params->trg == NULL || check_rg(aln, params);
}

static inline bool bc_listed(const char *bc, const params_t *params) {
  return params->sc_wl == NULL || (bc != NULL && str_hash_exists(params->sc_wl, bc));
}

static inline bool use_bc(const bam1_t *aln, const params_t *params) {
  if (params->sc_wl == NULL) return true;
  uint8_t *p = bam_aux_get(aln, params->sc_tag);
  return p != NULL && bc_listed(bam_aux2Z(p), params);
}

static inline bool read_is_visible(const bam1_t *aln, const void *tlist_c, const void *blist_c, const hts_pos_t qend, const params_t *params) {
  return whitelisted(tlist_c, aln, qend) && !blacklisted(blist_c, aln, qend) && use_rg(aln, params) && use_bc(aln, params);
}

// check_dups false ignores the duplicate flag (for library complexity).
static inline bool passes_filters_core(const bam1_t *aln, const hts_pos_t qlen, const params_t *params,
    const bool check_dups) {
  return params->use_all ||
    // -t and -b are not considered filters, but rather "visibility" options.
    (
      !(params->no_se && (aln->core.flag & BAM_FPAIRED) == 0)                               &&
      aln->core.qual >= params->mapq                                                        &&
      qlen <= params->qlen_max                                                              &&
      qlen >= params->qlen_min                                                              &&
      (!check_dups || params->use_dups || ((aln->core.flag & BAM_FDUP) == 0))               &&
      (is_1st(aln) || (params->use_2nd && is_2nd(aln)) || (params->use_chi && is_sup(aln))) &&
      frag_filter(aln, qlen, params)
    )
  ;
}

static inline bool passes_filters(const bam1_t *aln, const hts_pos_t qlen, const params_t *params) {
  return passes_filters_core(aln, qlen, params, true);
}

// ENCODE-style NRF/PBC1/PBC2. Keys: (start, end) per PE fragment via its
// leftmost mate, (start, end, strand) per SE read, plus a barcode hash when
// barcodes are used (--frags, --sc, --sc-whitelist); they arrive grouped by start.
typedef struct { int64_t b; uint64_t h; } cx_key_t;

typedef struct {
  hts_pos_t a;
  cx_key_t *k;
  int64_t n, m;
} cx_group_t;

static inline bool cx_lt(const cx_key_t x, const cx_key_t y) {
  return x.b < y.b || (x.b == y.b && x.h < y.h);
}

// FNV-1a; 0 for no barcode.
static inline uint64_t bc_hash(const char *s) {
  if (s == NULL) return 0;
  uint64_t h = 14695981039346656037ULL;
  for (; *s; s++) h = (h ^ (unsigned char) *s) * 1099511628211ULL;
  return h;
}

static int cmp_cx_key(const void *x, const void *y) {
  const cx_key_t a = *(const cx_key_t *) x, b = *(const cx_key_t *) y;
  return cx_lt(a, b) ? -1 : cx_lt(b, a);
}

// Insertion sort suits the usual small groups; qsort avoids O(n^2) on deep ones.
#define SMALL_SORT_MAX 32

static inline void cx_flush(cx_group_t *g, globals_t *gl) {
  if (g->n == 1) {
    gl->cx_distinct++; gl->cx_m1++; gl->cx_total++;
    g->n = 0;
    return;
  }
  if (g->n > SMALL_SORT_MAX) {
    qsort(g->k, g->n, sizeof(cx_key_t), cmp_cx_key);
  } else {
    for (int64_t i = 1; i < g->n; i++) {
      const cx_key_t v = g->k[i]; int64_t j = i;
      while (j > 0 && cx_lt(v, g->k[j - 1])) { g->k[j] = g->k[j - 1]; j--; }
      g->k[j] = v;
    }
  }
  for (int64_t i = 0, j; i < g->n; i = j) {
    for (j = i + 1; j < g->n && g->k[j].b == g->k[i].b && g->k[j].h == g->k[i].h; j++);
    gl->cx_distinct++;
    if (j - i == 1) gl->cx_m1++;
    else if (j - i == 2) gl->cx_m2++;
  }
  gl->cx_total += g->n;
  g->n = 0;
}

// The mate through which a proper pair's fragment is counted once.
#define null_get_filt(s) ((s) != NULL ? (s)->filt_n : 0)

static inline bool is_leftmost_mate(const bam1_t *aln) {
  const hts_pos_t pos = aln->core.pos, mpos = aln->core.mpos;
  return is_proper_mate(aln) &&
    (pos < mpos || (pos == mpos && (aln->core.flag & BAM_FREAD1) != 0));
}

static inline void cx_add(cx_group_t *g, globals_t *gl, const bam1_t *aln, const hts_pos_t qend,
    const uint64_t bch) {
  int64_t b;
  if ((aln->core.flag & BAM_FPAIRED) != 0) {
    if (!is_leftmost_mate(aln)) return;
    b = aln->core.pos + llabs(aln->core.isize);
  } else {
    b = -(2 * (int64_t) qend + !is_pos_strand(aln)) - 1;   // kept apart from PE keys
  }
  if (aln->core.pos != g->a) {
    cx_flush(g, gl);
    g->a = aln->core.pos;
  }
  if (g->n == g->m) {
    g->m = g->m ? 2 * g->m : 64;
    cx_key_t *p = realloc(g->k, g->m * sizeof(cx_key_t));
    if (p == NULL) quit("Out of memory.");
    g->k = p;
  }
  g->k[g->n].b = b;
  g->k[g->n].h = bch;
  g->n++;
}

static hts_pos_t bases_covered(const bam1_t *b) {
  int n_cigar = b->core.n_cigar;
  const uint32_t *cigar = bam_get_cigar(b);
  hts_pos_t l;
  if (b->core.l_qseq) {
    // Does l_qseq exclude intra splices?
    l = b->core.l_qseq;
    int kl, kr;
    // Soft clips may sit inside hard clips (e.g. 5H10S40M).
    for (kl = 0; kl < n_cigar; kl++) {
      if (bam_cigar_op(cigar[kl]) == BAM_CHARD_CLIP) continue;
      if (bam_cigar_op(cigar[kl]) == BAM_CSOFT_CLIP) {
        l -= bam_cigar_oplen(cigar[kl]);
      } else {
        break;
      }
    }
    for (kr = n_cigar-1; kr > kl; kr--) {
      if (bam_cigar_op(cigar[kr]) == BAM_CHARD_CLIP) continue;
      if (bam_cigar_op(cigar[kr]) == BAM_CSOFT_CLIP) {
        l -= bam_cigar_oplen(cigar[kr]);
      } else {
        break;
      }
    }
  } else {
    static const int query[16] = {
    //M I D N  S H P =  X B ? ?  ? ? ? ?
      1,1,0,0, 0,0,0,1, 1,0,0,0, 0,0,0,0
    };
    for (int k = l = 0; k < n_cigar; k++) {
      if (query[bam_cigar_op(cigar[k])]) {
        l += bam_cigar_oplen(cigar[k]);
      }
    }
  }
  return l;
}

// GC/AT counts over packed nt16 bases (A=1, C=2, G=4, T=8; other codes count
// as neither), packed as GC in the low 32 bits and AT in the high 32 bits.
#define NT_GC(n) ((uint64_t) ((n) == 2 || (n) == 4))
#define NT_AT(n) ((uint64_t) ((n) == 1 || (n) == 8))
#define NT_GCAT(n) (NT_GC(n) | (NT_AT(n) << 32))
#define BYTE_GCAT(x) (NT_GCAT((x) >> 4) + NT_GCAT((x) & 15))
#define GCAT_R4(i)  BYTE_GCAT(i), BYTE_GCAT(i + 1), BYTE_GCAT(i + 2), BYTE_GCAT(i + 3)
#define GCAT_R16(i) GCAT_R4(i), GCAT_R4(i + 4), GCAT_R4(i + 8), GCAT_R4(i + 12)
#define GCAT_R64(i) GCAT_R16(i), GCAT_R16(i + 16), GCAT_R16(i + 32), GCAT_R16(i + 48)

static const uint64_t gcat_nibble[16] = {
  NT_GCAT(0), NT_GCAT(1), NT_GCAT(2),  NT_GCAT(3),  NT_GCAT(4),  NT_GCAT(5),  NT_GCAT(6),  NT_GCAT(7),
  NT_GCAT(8), NT_GCAT(9), NT_GCAT(10), NT_GCAT(11), NT_GCAT(12), NT_GCAT(13), NT_GCAT(14), NT_GCAT(15)
};
static const uint64_t gcat_byte[256] = {
  GCAT_R64(0), GCAT_R64(64), GCAT_R64(128), GCAT_R64(192)
};

// Packed GC/AT counts for query positions [beg, end).
static inline uint64_t gcat_range(const uint8_t *seq, int beg, const int end) {
  uint64_t acc = 0;
  if (beg >= end) return 0;
  if (beg & 1) {
    acc += gcat_nibble[seq[beg >> 1] & 15];
    beg++;
  }
  const uint8_t *p = seq + (beg >> 1);
  const int nbytes = (end - beg) >> 1;
  int i = 0;
  // 16 bases per word: xk is bit k of each nibble; C/G set only bit 1 or 2,
  // A/T only bit 0 or 3. Order doesn't matter for a count, nor endianness.
  uint64_t gc_n = 0, at_n = 0;
  for (; i + 8 <= nbytes; i += 8) {
    uint64_t w;
    memcpy(&w, p + i, 8);
    const uint64_t m = 0x1111111111111111ULL;
    const uint64_t x0 = w & m, x1 = (w >> 1) & m, x2 = (w >> 2) & m, x3 = (w >> 3) & m;
    gc_n += (uint64_t) __builtin_popcountll((x1 ^ x2) & ~(x0 | x3));
    at_n += (uint64_t) __builtin_popcountll((x0 ^ x3) & ~(x1 | x2));
  }
  acc += gc_n | (at_n << 32);
  for (; i < nbytes; i++) acc += gcat_byte[p[i]];
  if ((end - beg) & 1) acc += gcat_nibble[p[nbytes] >> 4];
  return acc;
}

static void read_gc(const bam1_t *aln, int *at, int *gc) {
  const uint32_t *cigar = bam_get_cigar(aln);
  const uint8_t *seq = bam_get_seq(aln);
  const int l_qseq = aln->core.l_qseq;
  static const int query[16] = {
  //M I D N  S H P =  X B ? ?  ? ? ? ?
    1,1,0,0, 0,0,0,1, 1,0,0,0, 0,0,0,0
  };
  uint64_t acc = 0;
  // q only advances on query-consuming ops.
  for (int k = 0, q = 0, b, op; k < aln->core.n_cigar; k++) {
    op = bam_cigar_op(cigar[k]);
    b = bam_cigar_oplen(cigar[k]);
    if (query[op]) acc += gcat_range(seq, q, min(q + b, l_qseq));
    if (bam_cigar_type(op) & 1) q += b;
  }
  *gc += (int) (acc & 0xffffffffu);
  *at += (int) (acc >> 32);
}

static void add_read_to_tss(int32_t *tss, const int tss_size, int tss_offset, int qlen) {
  if (tss_offset < 0) {
    qlen -= (-1 * tss_offset);
    tss_offset = 0;
  }
  if (qlen + tss_offset > tss_size) {
    qlen = tss_size - tss_offset;
  }
  for (int i = tss_offset; i < tss_offset + qlen; i++) {
    tss[i]++;
  }
  if (tss_offset > tss_size) abort();
}

static void calc_flag_stats(const bam1_t *aln, stats_t *stats) {
  stats->dups_n     += (aln->core.flag & BAM_FDUP) != 0;
  stats->dups_pri_n += ((aln->core.flag & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY)) == 0) && ((aln->core.flag & BAM_FDUP) != 0);
  stats->se_n       += (aln->core.flag & BAM_FPAIRED) == 0;
  stats->pe_n       += (aln->core.flag & BAM_FPAIRED) != 0;
  stats->pri_n      += (aln->core.flag & (BAM_FSECONDARY|BAM_FSUPPLEMENTARY)) == 0;
  stats->sec_n      += (aln->core.flag & BAM_FSECONDARY) != 0;
  stats->sup_n      += (aln->core.flag & BAM_FSUPPLEMENTARY) != 0;
  stats->mated_n    += (aln->core.flag & (BAM_FPAIRED|BAM_FPROPER_PAIR)) == (BAM_FPAIRED|BAM_FPROPER_PAIR);
}

// One --bed line per read; paired reads get a /1 or /2 name suffix.
static int write_bed6(BGZF *bed_f, const char *chr, const bam1_t *aln,
    const hts_pos_t beg, const hts_pos_t end) {
  const char *qname = bam_get_qname(aln);
  const size_t chr_len = strlen(chr), qname_len = strlen(qname);
  const bool paired = (aln->core.flag & BAM_FPAIRED) != 0;
  const char mate = is_frag_r1(aln) ? '1' : '2';
  const char strand = is_pos_strand(aln) ? '+' : '-';
  if (chr_len + qname_len + BGZF_LINE_FIXED > BGZF_LINE_MAX) {
    if (paired) {
      return bgzf_printf(bed_f, "%s\t%" PRId64 "\t%" PRId64 "\t%s/%c\t%d\t%c\n", chr, (int64_t) beg, (int64_t) end, qname, mate, aln->core.qual, strand);
    }
    return bgzf_printf(bed_f, "%s\t%" PRId64 "\t%" PRId64 "\t%s\t%d\t%c\n", chr, (int64_t) beg, (int64_t) end, qname, aln->core.qual, strand);
  }
  char buf[BGZF_LINE_MAX], *p = buf;
  p = bgzf_fmt_str(p, chr, chr_len); *p++ = '\t';
  p = bgzf_fmt_i64(p, beg); *p++ = '\t';
  p = bgzf_fmt_i64(p, end); *p++ = '\t';
  p = bgzf_fmt_str(p, qname, qname_len);
  if (paired) { *p++ = '/'; *p++ = mate; }
  *p++ = '\t';
  p = bgzf_fmt_i64(p, aln->core.qual); *p++ = '\t';
  *p++ = strand; *p++ = '\n';
  return bgzf_write(bed_f, buf, (size_t) (p - buf)) < 0 ? -1 : 0;
}

// stats_t handling ----------------------------------------------------------------------

static stats_t *init_stats(const int i, const bam_hdr_t *hdr, const params_t *params) {
  stats_t *stats = alloc(sizeof(stats_t));
  stats->id = i;
  stats->type = SEQ_NUCL;
  stats->size = hdr->target_len[i];
  // Merged, as --quant keeps overlapping peaks apart.
  stats->peaks_n = bed_n_merged_in_chr(params->peaks, hdr->target_name[i]);
  stats->tss_n = bed_n_in_chr(params->tss, hdr->target_name[i]);
  stats->blist_n = bed_n_in_chr(params->blist, hdr->target_name[i]);
  stats->tlist_n = bed_n_in_chr(params->tlist, hdr->target_name[i]);
  stats->peaks_total = bed_total(params->peaks, hdr->target_name[i], hdr->target_len[i]);
  stats->tss_total = bed_total(params->tss, hdr->target_name[i], hdr->target_len[i]);
  if (use_seq(hdr->target_name[i], params->tseqs)) {
    stats->actual = actual_size(hdr->target_name[i], hdr->target_len[i], params);
  }
  if (params->peaks != NULL) {
    // TODO: Restrict this to peaks overlapping target list/outside blacklist.
    stats->peak_total = bed_total(params->peaks, hdr->target_name[i], hdr->target_len[i]);
  }
  if (str_hash_exists(params->mito, hdr->target_name[i])) {
    stats->type = SEQ_MITO;
  }
  if (str_hash_exists(params->pltd, hdr->target_name[i])) {
    if (stats->type == SEQ_MITO) {
      quit("Error: Found matching names in --mitochondria and --plastids.");
    }
    stats->type = SEQ_PLTD;
  }
  return stats;
}

static void init_stats_list(results_t *results, const bam_hdr_t *hdr, const params_t *params) {
  results->seqs = init_stats(0, hdr, params);
  stats_t *prev = results->seqs;
  for (int i = 1; i < hdr->n_targets; i++) {
    prev->next = init_stats(i, hdr, params);
    prev = prev->next;
  }
}

static void calc_summary_stats(stats_t *stats, const params_t *params) {
  if (stats->actual == 0) return;
  if ((stats->at + stats->gc + stats->n) > 0) {
    stats->gc_pct = (double) stats->gc / (double) (stats->at + stats->gc + stats->n);
  }
  if (stats->filt_n > 0) {
    stats->avg_qlen = (double) stats->qlen_total / (double) stats->filt_n;
  }
  if (stats->mapq_n > 0) {
    stats->avg_mapq = (double) stats->mapq_total / (double) stats->mapq_n;
  }
  if (stats->frags_n > 0) {
    stats->avg_flen = (double) stats->flen_total / (double) stats->frags_n;
  }
  if (params->peaks != NULL && stats->filt_n > 0) {
    stats->frip = (double) stats->rip_n / (double) stats->filt_n;
  }
  if (stats->pri_n > 0) {
    stats->nrf = (double) (stats->pri_n - stats->dups_pri_n) / (double) stats->pri_n;
  }
  stats->avg_cov = (double) stats->depth_total / (double) stats->actual;
  // Bases covered by any read span (deletions included) over the actual size.
  stats->naive_cov = (double) stats->cov / (double) stats->actual;
}

static void calc_nucl_shared_stats_depth(const int64_t *arr, const int arr_max, const double arr_avg, int64_t *mem_pct1, int64_t *mem_pct99, int64_t *mem_max, int64_t *mem_min, double *mem_avg, double *mem_sd, const bool use_arr_avg) {
  int64_t tmp_total = 0, tmp_n = 0, tmp_max, tmp_min = 0;
  for (int i = 0; i < arr_max + 1; i++) {
    if (arr[i]) {
      tmp_min = i;
      break;
    }
  }
  // Be careful, very easy to run into integer overflow issues with regular ints here.
  for (int64_t i = 0; i < arr_max + 1; i++) {
    tmp_total += arr[i] * i;
    tmp_n += arr[i];
    if (arr[i]) tmp_max = i;
  }
  if (tmp_n == 0) return;
  int64_t tmp_i1 = tmp_n / 100, tmp_i1n = 0;
  for (int64_t i = 0; i < arr_max + 1; i++) {
    tmp_i1n += arr[i];
    if (tmp_i1n > tmp_i1) {
      *mem_pct1 = i;
      break;
    }
  }
  int64_t tmp_i99 = (tmp_n * 99) / 100, tmp_i99n = 0;
  for (int64_t i = 0; i < arr_max + 1; i++) {
    tmp_i99n += arr[i];
    if (tmp_i99n > tmp_i99) {
      *mem_pct99 = i;
      break;
    }
  }
  *mem_max = tmp_max;
  *mem_min = tmp_min;
  double tmp_avg = (double) tmp_total / (double) tmp_n;
  if (use_arr_avg) {
    tmp_avg = arr_avg;
  } else {
    if (mem_avg != NULL) {
      *mem_avg = tmp_avg;
    }
  }
  double var = 0, square_sum = 0;
  for (int64_t i = 0; i < arr_max + 1; i++) {
    var = (double) i - tmp_avg;
    var = var * var;
    square_sum += var * (double) arr[i];
  }
  square_sum /= (double) tmp_n;
  *mem_sd = sqrt(square_sum);
}

static void calc_nucl_shared_stats_core(const int32_t *arr, const int arr_max, const double arr_avg, int64_t *mem_pct1, int64_t *mem_pct99, int64_t *mem_max, int64_t *mem_min, double *mem_avg, double *mem_sd, const bool use_arr_avg) {
  int64_t tmp_total = 0, tmp_n = 0, tmp_max, tmp_min = 0;
  for (int i = 0; i < arr_max + 1; i++) {
    if (arr[i]) {
      tmp_min = i;
      break;
    }
  }
  // Be careful, very easy to run into integer overflow issues with regular ints here.
  for (int64_t i = 0; i < arr_max + 1; i++) {
    tmp_total += (int64_t) arr[i] * i;
    tmp_n += arr[i];
    if (arr[i]) tmp_max = i;
  }
  if (tmp_n == 0) return;
  int64_t tmp_i1 = tmp_n / 100, tmp_i1n = 0;
  for (int64_t i = 0; i < arr_max + 1; i++) {
    tmp_i1n += arr[i];
    if (tmp_i1n > tmp_i1) {
      *mem_pct1 = i;
      break;
    }
  }
  int64_t tmp_i99 = (tmp_n * 99) / 100, tmp_i99n = 0;
  for (int64_t i = 0; i < arr_max + 1; i++) {
    tmp_i99n += arr[i];
    if (tmp_i99n > tmp_i99) {
      *mem_pct99 = i;
      break;
    }
  }
  *mem_max = tmp_max;
  *mem_min = tmp_min;
  double tmp_avg = (double) tmp_total / (double) tmp_n;
  if (use_arr_avg) {
    tmp_avg = arr_avg;
  } else {
    if (mem_avg != NULL) {
      *mem_avg = tmp_avg;
    }
  }
  double var = 0, square_sum = 0;
  for (int i = 0; i < arr_max + 1; i++) {
    var = (double) i - tmp_avg;
    var = var * var;
    square_sum += var * (double) arr[i];
  }
  square_sum /= (double) tmp_n;
  *mem_sd = sqrt(square_sum);
}

static void calc_nucl_shared_stats(stats_t *stats, const globals_t *nucl_shared, const params_t *params) {
  if (params->tss != NULL) {
    int tes_bkg_n = params->tss_size / 4;
    int tes_tss_n = params->tss_size / 10;
    int64_t tes_bkg_sum = 0, tes_tss_max = 0;
    for (int i = 0; i < tes_bkg_n; i++) {
      tes_bkg_sum += nucl_shared->tss[i];
    }
    int tes_tss_n_i = params->tss_size / 2 - tes_tss_n / 2;
    for (int i = tes_tss_n_i; i < tes_tss_n_i + tes_tss_n; i++) {
      tes_tss_max = max(tes_tss_max, nucl_shared->tss[i]);
    }
    if (tes_tss_max == 0) {
      stats->tes = 0.0;
    } else if (tes_bkg_sum == 0) {
      stats->tes = (double) tes_tss_max;
    } else {
      double tes_bkg_avg = (double) tes_bkg_sum / (double) tes_bkg_n;
      stats->tes = (double)tes_tss_max / tes_bkg_avg;
    }
  }
  // Relies on depths holding at least 0 and 1.
  if (!params->omit_depth) {
    int64_t depths_total = 0;
    for (int i = 0; i < params->depth_max + 1; i++) {
      depths_total += nucl_shared->depths[i];
    }
    nucl_shared->depths[0] -= (depths_total - stats->actual);
    stats->genom_cov = (double) (stats->actual - nucl_shared->depths[0]) / (double) stats->actual;
    if (stats->genom_cov > 1.0) stats->genom_cov = 1.0;
    calc_nucl_shared_stats_depth(nucl_shared->depths, params->depth_max, 0,
        &(stats->pct1_depth), &(stats->pct99_depth), &(stats->max_depth),
        &(stats->min_depth), &(stats->avg_depth), &(stats->sd_depth), false);
  }
  if (!params->omit_gc) {
    calc_nucl_shared_stats_core(nucl_shared->read_gc, 100, 100.0 * stats->gc_pct,
        &(stats->pct1_gc), &(stats->pct99_gc), &(stats->max_gc),
        &(stats->min_gc), NULL, &(stats->sd_gc), true);
  }
  calc_nucl_shared_stats_core(nucl_shared->mapqs, params->mapq255 ? 255 : 254, 0,
      &(stats->pct1_mapq), &(stats->pct99_mapq), &(stats->max_mapq),
      &(stats->min_mapq), &(stats->avg_mapq2), &(stats->sd_mapq), false);
  calc_nucl_shared_stats_core(nucl_shared->read_sizes, params->qhist_max, 0,
      &(stats->pct1_qlen), &(stats->pct99_qlen), &(stats->max_qlen),
      &(stats->min_qlen), NULL, &(stats->sd_qlen), false);
  calc_nucl_shared_stats_core(nucl_shared->frag_sizes, params->fhist_max, 0,
      &(stats->pct1_flen), &(stats->pct99_flen), &(stats->max_flen),
      &(stats->min_flen), NULL, &(stats->sd_flen), false);
}

static void merge_two_stats(stats_t *s, const stats_t *s0) {
#ifndef NO_STAT_SIZE_CHECK  // Since the check is not portable...
#ifndef STAT_SIZE
#define STAT_SIZE 568
#endif
// If this assert triggers, make sure to update this function!!!
  assert(sizeof(stats_t) == STAT_SIZE);
#endif
  s->size        += s0->size;
  s->actual      += s0->actual;
  s->peak_total  += s0->peak_total;
  s->peaks_total += s0->peaks_total;
  s->peaks_n     += s0->peaks_n;
  s->tss_n       += s0->tss_n;
  s->blist_n     += s0->blist_n;
  s->tlist_n     += s0->tlist_n;
  s->reads_n     += s0->reads_n;
  s->dups_n      += s0->dups_n;
  s->dups_pri_n  += s0->dups_pri_n;
  s->se_n        += s0->se_n;
  s->pe_n        += s0->pe_n;
  s->un_n        += s0->un_n;
  s->pri_n       += s0->pri_n;
  s->sec_n       += s0->sec_n;
  s->sup_n       += s0->sup_n;
  s->mated_n     += s0->mated_n;
  s->bl_n        += s0->bl_n;
  s->filt_n      += s0->filt_n;
  s->rip_n       += s0->rip_n;
  s->frags_n     += s0->frags_n;
  s->at          += s0->at;
  s->gc          += s0->gc;
  s->n           += s0->n;
  s->cov         += s0->cov;
  s->qlen_total  += s0->qlen_total;
  s->depth_total += s0->depth_total;
  s->flen_total  += s0->flen_total;
  s->mapq_total  += s0->mapq_total;
  s->mapq_n      += s0->mapq_n;
}

static stats_t *copy_stats(stats_t *stats) {
  stats_t *copy = alloc(sizeof(stats_t));
  *copy = *stats;
  copy->id = 0;
  copy->next = NULL;
  return copy;
}

static stats_t *merge_all_stats_by_type(stats_t *seqs, const int n, enum seq_type type, const params_t *params) {
  if (n == 0) {
    return NULL;
  } else if (n == 1) {
    stats_t *tmp;
    while (seqs != NULL) {
      tmp = seqs;
      seqs = seqs->next;
      if (tmp->actual > 0 && tmp->type == type) {
        return copy_stats(tmp);
      }
    }
    quit("Internal error: could not find any sequence matching requested type!");
  } else {
    stats_t *merged = alloc(sizeof(stats_t));
    merged->type = type;
    stats_t *tmp;
    while (seqs != NULL) {
      tmp = seqs;
      seqs = seqs->next;
      if (tmp->actual > 0 && tmp->type == type) {
        merge_two_stats(merged, tmp);
      }
    }
    calc_summary_stats(merged, params);
    return merged;
  }
}

// --frags-out: fragments file ---------------------------------------------------------

// Fragments are grouped by start (like library complexity) to count copies
// of the same fragment and barcode; lines come out sorted by start and end.
// bc is an offset into names, which can move as it grows; s points to it in a flush.
typedef struct { int64_t end; size_t bc; const char *s; } fo_key_t;

typedef struct {
  BGZF *f;
  const char *chr;
  hts_pos_t a, fwd, rev;
  fo_key_t *k;
  int64_t n, m;
  kstring_t names;
} fo_t;

static int cmp_fo_key(const void *x, const void *y) {
  const fo_key_t *a = x, *b = y;
  if (a->end != b->end) return a->end < b->end ? -1 : 1;
  return strcmp(a->s, b->s);
}

static void fo_flush(fo_t *o) {
  for (int64_t i = 0; i < o->n; i++) o->k[i].s = o->names.s + o->k[i].bc;
  if (o->n > SMALL_SORT_MAX) {
    qsort(o->k, o->n, sizeof(fo_key_t), cmp_fo_key);
  } else {
    for (int64_t i = 1; i < o->n; i++) {
      const fo_key_t v = o->k[i]; int64_t j = i;
      while (j > 0 && cmp_fo_key(&v, &o->k[j - 1]) < 0) { o->k[j] = o->k[j - 1]; j--; }
      o->k[j] = v;
    }
  }
  const hts_pos_t beg = o->a + o->fwd;
  for (int64_t i = 0, j; i < o->n; i = j) {
    const char *bc = o->k[i].s;
    for (j = i + 1; j < o->n && o->k[j].end == o->k[i].end && strcmp(o->k[j].s, bc) == 0; j++);
    const hts_pos_t end = o->k[i].end - o->rev;
    if (end > beg) {
      bgzf_printf(o->f, "%s\t%"PRId64"\t%"PRId64"\t%s\t%"PRId64"\n", o->chr, (int64_t) beg, (int64_t) end, bc, j - i);
    }
  }
  o->n = 0;
  o->names.l = 0;
}

static void fo_add(fo_t *o, const bam1_t *aln, const char *bc) {
  if (aln->core.pos != o->a) {
    fo_flush(o);
    o->a = aln->core.pos;
  }
  if (o->n == o->m) {
    o->m = o->m ? 2 * o->m : 64;
    fo_key_t *p = realloc(o->k, o->m * sizeof(fo_key_t));
    if (p == NULL) quit("Out of memory.");
    o->k = p;
  }
  o->k[o->n].end = aln->core.pos + llabs(aln->core.isize);
  o->k[o->n].bc = o->names.l;
  o->n++;
  kputs(bc != NULL ? bc : ".", &o->names);
  kputc('\0', &o->names);
}

// --sc: per-barcode table ----------------------------------------------------------

KHASH_MAP_INIT_STR(bc, uint32_t)

typedef struct {
  uint32_t reads, dups, excluded, pass, pass_nucl, pass_mito, pass_pltd;
  uint32_t frags, nfr, mono, rip, tss_center, tss_flank;
} sc_cell_t;

typedef struct {
  khash_t(bc) *h;
  char **names;
  sc_cell_t *cells;
  uint32_t n, m;
  int64_t untagged;
} sc_t;

typedef struct { const char *name; const sc_cell_t *c; } sc_row_t;

static sc_t *sc_init(void) {
  sc_t *sc = alloc(sizeof(sc_t));
  sc->h = kh_init(bc);
  return sc;
}

static void sc_destroy(sc_t *sc) {
  if (sc == NULL) return;
  for (uint32_t i = 0; i < sc->n; i++) free(sc->names[i]);
  free(sc->names);
  free(sc->cells);
  kh_destroy(bc, sc->h);
  free(sc);
}

// The read's barcode entry, or NULL if it has none (bc) or fails -r/-R.
static sc_cell_t *sc_cell(sc_t *sc, const bam1_t *aln, const char *bc, const params_t *params) {
  if (!use_rg(aln, params)) return NULL;
  if (bc == NULL) {
    sc->untagged++;
    return NULL;
  }
  int absent;
  khint_t k = kh_put(bc, sc->h, bc, &absent);
  if (absent < 0) quit("Out of memory.");
  if (absent) {
    if (sc->n == sc->m) {
      sc->m = sc->m ? 2 * sc->m : 1024;
      char **names = realloc(sc->names, sc->m * sizeof(char *));
      sc_cell_t *cells = realloc(sc->cells, sc->m * sizeof(sc_cell_t));
      if (names == NULL || cells == NULL) quit("Out of memory.");
      sc->names = names; sc->cells = cells;
    }
    char *name = strdup(bc);
    if (name == NULL) quit("Out of memory.");
    kh_key(sc->h, k) = name;
    kh_val(sc->h, k) = sc->n;
    sc->names[sc->n] = name;
    memset(&sc->cells[sc->n], 0, sizeof(sc_cell_t));
    sc->n++;
  }
  sc_cell_t *c = &sc->cells[kh_val(sc->h, k)];
  c->reads++;
  if ((aln->core.flag & BAM_FDUP) != 0) c->dups++;
  return c;
}

// Per-cell TSS enrichment (as in Signac): insertions within 50 bp of a TSS over
// those in the outer 100 bp of the --tss-size window, per bp, over all TSSs.
#define SC_TSS_CENTER 50
#define SC_TSS_FLANK 100

static void sc_add_tss(sc_cell_t *c, const hts_pos_t *tss, const int n, const hts_pos_t ins,
    const hts_pos_t reach) {
  int lo = 0, hi = n;
  while (lo < hi) {
    const int mid = lo + (hi - lo) / 2;
    if (tss[mid] < ins - reach) lo = mid + 1; else hi = mid;
  }
  for (int i = lo; i < n && tss[i] <= ins + reach; i++) {
    const hts_pos_t d = ins > tss[i] ? ins - tss[i] : tss[i] - ins;
    if (d <= SC_TSS_CENTER) c->tss_center++;
    else if (d > reach - SC_TSS_FLANK) c->tss_flank++;
  }
}

static int cmp_pos_t(const void *x, const void *y) {
  const hts_pos_t a = *(const hts_pos_t *) x, b = *(const hts_pos_t *) y;
  return a < b ? -1 : (a > b ? 1 : 0);
}

static int cmp_sc_row(const void *x, const void *y) {
  const sc_row_t *a = x, *b = y;
  if (a->c->frags != b->c->frags) return a->c->frags > b->c->frags ? -1 : 1;
  if (a->c->pass != b->c->pass) return a->c->pass > b->c->pass ? -1 : 1;
  return strcmp(a->name, b->name);
}

static void fmt_ratio(char *buf, const size_t n, const bool ok, const double num, const double den) {
  if (!ok || den <= 0) snprintf(buf, n, "NA");
  else snprintf(buf, n, "%.6g", num / den);
}

// Rows with at least --sc-min-frags fragments, most fragments first.
static void sc_write(sc_t *sc, const char *fn, const params_t *params, results_t *results) {
  results->sc_seen = sc->n;
  results->sc_untagged = sc->untagged;
  char *path = NULL;
  BGZF *f = init_sc_f(fn, params, &path);
  if (f == NULL) return;
  results->sc_fn = path;
  sc_row_t *rows = alloc(sizeof(sc_row_t) * (sc->n > 0 ? sc->n : 1));
  uint32_t nr = 0;
  for (uint32_t i = 0; i < sc->n; i++) {
    if (sc->cells[i].frags >= (uint32_t) params->sc_min_frags) {
      rows[nr].name = sc->names[i];
      rows[nr].c = &sc->cells[i];
      nr++;
    }
  }
  qsort(rows, nr, sizeof(sc_row_t), cmp_sc_row);
  const bool region = params->tlist != NULL || params->blist != NULL;
  const bool tss = params->sc_tss != NULL && params->tss_size / 2 > SC_TSS_CENTER + SC_TSS_FLANK;
  bgzf_puts(f, "barcode\treads\tpassing_filters\tfragments\tduplicates\tmito_fraction\t"
      "plastid_fraction\tblacklist_fraction\tfrip\ttss_enrichment\tnucleosome_ratio\n");
  char mito[32], pltd[32], bl[32], frip[32], tes[32], nuc[32];
  for (uint32_t i = 0; i < nr; i++) {
    const sc_cell_t *c = rows[i].c;
    fmt_ratio(mito, sizeof(mito), true, c->pass_mito, c->pass);
    fmt_ratio(pltd, sizeof(pltd), true, c->pass_pltd, c->pass);
    fmt_ratio(bl, sizeof(bl), region, c->excluded, c->reads);
    fmt_ratio(frip, sizeof(frip), params->peaks != NULL, c->rip, c->pass_nucl);
    fmt_ratio(tes, sizeof(tes), tss && c->tss_flank > 0,
        c->tss_center / (2.0 * SC_TSS_CENTER + 1.0), c->tss_flank / (2.0 * SC_TSS_FLANK));
    fmt_ratio(nuc, sizeof(nuc), true, c->mono, c->nfr);
    bgzf_printf(f, "%s\t%u\t%u\t%u\t%u\t%s\t%s\t%s\t%s\t%s\t%s\n", rows[i].name,
        c->reads, c->pass, c->frags, c->dups, mito, pltd, bl, frip, tes, nuc);
  }
  results->sc_written = nr;
  free(rows);
  if (bgzf_close(f) < 0) error(params->qerr, "Failed to close barcode table for '%s'.", fn);
}

// Shared with peaks.c ----------------------------------------------------------------------
// The single source of truth for the peak-calling read set and insertion sites.

bool quaqc_read_passes(const bam1_t *aln, const char *seq, const params_t *params,
    hts_pos_t *qend_out, hts_pos_t *qlen_out) {
  if ((aln->core.flag & BAM_FUNMAP) != 0) return false;
  const hts_pos_t qend = bam_endpos(aln);     // Half open, as in Pass A.
  const hts_pos_t qlen = bases_covered(aln);
  if (qend_out != NULL) *qend_out = qend;
  if (qlen_out != NULL) *qlen_out = qlen;
  return read_is_visible(aln, bed_chr(params->tlist, seq), bed_chr(params->blist, seq), qend, params) &&
    passes_filters(aln, qlen, params);
}

hts_pos_t quaqc_insertion_site(const bam1_t *aln, const hts_pos_t qend,
    const hts_pos_t seqlen, const params_t *params) {
  // Mirrors the --bed-ins / --quant insertion expression in quaqc_run().
  const hts_pos_t tn5_fwd = params->tn5_shift ? params->tn5_fwd : 0;
  const hts_pos_t tn5_rev = params->tn5_shift ? params->tn5_rev : 0;
  hts_pos_t c = is_pos_strand(aln)
    ? aln->core.pos + tn5_fwd
    : (qend - 1) - tn5_rev;
  if (c < 0) c = 0;
  if (seqlen > 0 && c >= seqlen) c = seqlen - 1;
  return c;
}

// quaqc_run ----------------------------------------------------------------------

void quaqc_run(const char *fn, htsFile *bam, results_t *results, const params_t *params, quant_t *quant, const int file_index) {

  results->time_start = time(NULL);
  time_t time_start = time(NULL);
  bam1_t *aln = NULL;
  bam_hdr_t *hdr = NULL;
  hts_itr_t *itr = NULL;
  void *depths = NULL;
  void *bedGraph = NULL;
  void *bed = NULL;
  samFile *filt_bam = NULL;
  depths = init_depths();
  BGZF *bedGraph_f = NULL;
  char *bedGraph_fn = NULL;
  fo_t fo = { 0 };
  fo.a = -1;
  BGZF *bed_f = NULL;
  peak_cuts_t *peak_cuts = NULL;
  cx_group_t cx = { -1, NULL, 0, 0 };
  sc_t *sc = params->sc ? sc_init() : NULL;
  hts_pos_t *sc_tss = NULL;
  int sc_tss_n = 0, sc_tss_m = 0;
  frags_t *fr = NULL;
  stats_t **stats_tid = NULL;
  bool *visited = NULL;

  if (params->bedGraph || params->bigwig) {
    bedGraph = init_bedGraph(params);
    bedGraph_f = params->bedGraph ? init_bedGraph_f(fn, params, &bedGraph_fn) :
      init_bigwig_tmp_f(fn, params, &bedGraph_fn);
  }

  if (params->frags_out) {
    fo.f = init_frags_out_f(fn, params);
    fo.fwd = params->tn5_fwd;
    // With --frags, undo the size restored by --frags-tn5 to write ends as read.
    fo.rev = params->frags ? params->frags_tn5_fwd + params->frags_tn5_rev : params->tn5_rev;
  }

  if (params->bed) {
    bed = params->bed_ins ? init_bed() : NULL;
    bed_f = init_bed_f(fn, params);
  }

  if (bam != NULL) {
    hdr = sam_hdr_read(bam);
  } else {
    fr = frags_open(fn, params, &hdr);
  }
  if (hdr == NULL) {
    error(params->qerr, "Failed to open header: %s", fn);
    goto run_quaqc_end;
  }
  // Check read groups if necessary.
  if (bam != NULL && params->trg != NULL && strcmp("RG", params->rg_tag) == 0) {
    int rg_n = sam_hdr_count_lines(hdr, "RG");
    if (rg_n < 1) {
      error(params->qerr, "No read group info in header for file '%s'.", fn);
      goto run_quaqc_end;
    }
    kstring_t hdr_line = { 0, 0, NULL };
    int rg_trg_n = 0;
    for (unsigned int i = 0; i != str_hash_end(params->trg); i++) {
      if (str_ind_exists(params->trg, i) &&
          sam_hdr_find_line_id(hdr, "RG", "ID", str_hash_key(params->trg, i), &hdr_line) == 0) {
        rg_trg_n++;
      }
    }
    ks_free(&hdr_line);
    if (rg_trg_n == 0) {
      error(params->qerr, "No target read groups in header for file '%s'.", fn);
      goto run_quaqc_end;
    }
  }
  aln = bam_init1();

  if (!hdr->n_targets) {
    if (bam == NULL || !bam->fn_aux) {
      error(params->qerr, "Missing header for file '%s'.", fn);
    } else {
      error(params->qerr, "Missing header or bad chrom.sizes for file '%s'.", fn);
    }
    goto run_quaqc_end;
  }

  if (params->save) {
    filt_bam = init_filtered_bam(hdr, fn, params);
    if (filt_bam == NULL) {
      warn("Giving up on creating new BAM for this sample, continuing with QC.");
    }
  }

  results->seq_n = hdr->n_targets;
  if (bam != NULL) {
    results->r_unmapped += hts_idx_get_n_no_coor(bam->idx);
    for (uint64_t i = 0, m, u; i < hdr->n_targets; i++) {
      hts_idx_get_stat(bam->idx, i, &m, &u);
      results->r_mapped   += (int64_t) m;
      results->r_unmapped += (int64_t) u;
    }
    results->r_total = results->r_mapped + results->r_unmapped;
  }

  init_stats_list(results, hdr, params);
  results->seq_names = alloc(sizeof(char *) * hdr->n_targets);
  for (int i = 0; i < hdr->n_targets; i++) {
    results->seq_names[i] = strdup(hdr->target_name[i]);
    if (results->seq_names[i] == NULL) quit("Out of memory.");
  }

  // Record insertion sites for --call-peaks so it need not re-read the BAM
  // (always with --frags, which cannot be re-read by sequence).
  if (params->call_peaks && (!params->low_mem || fr != NULL)) peak_cuts = peak_cuts_init(hdr);

  stats_tid = alloc(sizeof(stats_t *) * hdr->n_targets);
  visited = alloc(sizeof(bool) * hdr->n_targets);
  for (stats_t *s = results->seqs; s != NULL; s = s->next) stats_tid[s->id] = s;
  int64_t frags_unused = 0;

  const hts_pos_t tn5_fwd = params->tn5_shift ? params->tn5_fwd : 0;
  const hts_pos_t tn5_rev = params->tn5_shift ? params->tn5_rev : 0;
  const hts_pos_t bg_tn5_fwd = params->bg_tn5 ? params->tn5_fwd : 0;
  const hts_pos_t bg_tn5_rev = params->bg_tn5 ? params->tn5_rev : 0;
  const hts_pos_t bed_tn5_fwd = params->bed_tn5 ? params->tn5_fwd : 0;
  const hts_pos_t bed_tn5_rev = params->bed_tn5 ? params->tn5_rev : 0;
  const hts_pos_t quant_tn5_fwd = params->quant_tn5 ? params->tn5_fwd : 0;
  const hts_pos_t quant_tn5_rev = params->quant_tn5 ? params->tn5_rev : 0;
  // Not --frags-out alone, which must not change the metrics.
  const bool cx_bc = params->sc || params->frags || params->sc_wl != NULL;
  int itr_ret, at, gc, n, nucl_n = 0, pltd_n = 0, mito_n = 0, tss_offset;
  int64_t proc_n = 0, quant_peak_index, wl_tagged = 0, wl_hit = 0;
  hts_pos_t qend, qlen, flen, last_start, last_end, tss_qbeg, tss_qend, bg_qbeg0, bg_qbeg, bg_qend;
  hts_pos_t quant_beg, quant_end, bed_qbeg, bed_qend;
  stats_t *stats;
  int64_t unvisited = 0;
  // Sequences in header order, or for --frags in the order they appear in
  // the file (then any without fragments).
  for (int64_t k = 0, i; k < hdr->n_targets; k++) {
    i = k;
    if (fr != NULL) {
      const int t = frags_next_tid(fr);
      if (t == -2) goto run_quaqc_end;
      if (t >= 0) {
        i = t;
      } else {
        while (visited[unvisited]) unvisited++;
        i = unvisited;
      }
    } else {
      itr = sam_itr_querys(bam->idx, hdr, hdr->target_name[i]);
      if (itr == NULL) {
        error(params->qerr, "Failed to iterate over input: %s", fn);
        goto run_quaqc_end;
      }
    }
    visited[i] = true;
    stats = stats_tid[i];
    fo.chr = hdr->target_name[i];
    last_start = last_end = 0;

    results->seq_sum += stats->size;
    switch (stats->type) {
      case SEQ_NUCL:
        results->nuc_sum += stats->size;
        results->nuc_n++;
        break;
      case SEQ_MITO:
        results->mito_sum += stats->size;
        results->mito_n++;
        break;
      case SEQ_PLTD:
        results->pltd_sum += stats->size;
        results->pltd_n++;
        break;
    }

    if (use_seq(hdr->target_name[i], params->tseqs)) {
      results->seq_act += stats->actual;
      if (stats->actual > 0) {
        switch (stats->type) {
          case SEQ_NUCL:
            results->nuc_act += stats->actual;
            nucl_n++;
            break;
          case SEQ_PLTD:
            results->pltd_act += stats->actual;
            pltd_n++;
            break;
          case SEQ_MITO:
            results->mito_act += stats->actual;
            mito_n++;
            break;
        }
      }
      // Resolve BED interval lists once per chromosome.
      const void *tlist_c = bed_chr(params->tlist, hdr->target_name[i]);
      const void *blist_c = bed_chr(params->blist, hdr->target_name[i]);
      const void *peaks_c = bed_chr(params->peaks, hdr->target_name[i]);
      const void *tss_c   = bed_chr(params->tss,   hdr->target_name[i]);
      sc_tss_n = 0;
      if (sc != NULL && params->sc_tss != NULL) {
        const void *p = bed_chr(params->sc_tss, hdr->target_name[i]);
        sc_tss_n = bed_chr_n(p);
        if (sc_tss_n > sc_tss_m) {
          free(sc_tss);
          sc_tss_m = sc_tss_n;
          sc_tss = alloc(sizeof(hts_pos_t) * sc_tss_m);
        }
        for (int k = 0; k < sc_tss_n; k++) {
          hts_pos_t b, e;
          bed_chr_range(p, k, &b, &e);
          sc_tss[k] = b + (e - b) / 2;
        }
        qsort(sc_tss, sc_tss_n, sizeof(hts_pos_t), cmp_pos_t);
      }
      // Matches the chromosomes quaqc_call_peaks() scores.
      const bool keep_cuts = peak_cuts != NULL && stats->type == SEQ_NUCL && stats->actual > 0;
      while ((itr_ret = fr != NULL ? frags_next(fr, i, aln) : sam_itr_next(bam, itr, aln)) >= 0) {
        if (unlikely((aln->core.flag & BAM_FUNMAP) != 0)) continue;
        proc_n++; stats->reads_n++; results->r_seen++;

        if (proc_n % 10000000 == 0) {
          vvmsg("... %s: processed %'"PRId64" M reads, %.1f%% passing filters\n", fn, proc_n / 1000000, 100.0 * (double)results->r_filt / (double)(proc_n - 1));
        }

        qend = bam_endpos(aln); // Half open!!!
        qlen = bases_covered(aln);

        calc_flag_stats(aln, stats);
        const char *bc = NULL;
        if (params->sc || params->frags || params->frags_out || params->sc_wl != NULL) {
          uint8_t *bcp = bam_aux_get(aln, params->sc_tag);
          if (bcp != NULL) bc = bam_aux2Z(bcp);
        }
        const bool listed = bc_listed(bc, params);
        if (params->sc_wl != NULL && bc != NULL) {
          wl_tagged++;
          wl_hit += listed;
        }
        // Untagged reads are counted even when the whitelist leaves them out.
        sc_cell_t *cell = sc != NULL && (listed || bc == NULL) ? sc_cell(sc, aln, bc, params) : NULL;

        // Post-filter stats

        if (likely(read_is_visible(aln, tlist_c, blist_c, qend, params))) {
          // Library complexity ignores the duplicate filter.
          const bool pass_nodup = passes_filters_core(aln, qlen, params, false);
          if (stats->type == SEQ_NUCL && pass_nodup) cx_add(&cx, results->nucl_shared, aln, qend, cx_bc ? bc_hash(bc) : 0);
          if (fo.f != NULL && pass_nodup && is_leftmost_mate(aln)) fo_add(&fo, aln, bc);
          if (likely(pass_nodup && (params->use_all || params->use_dups || (aln->core.flag & BAM_FDUP) == 0))) {
            stats->filt_n++; results->r_filt++;
            if (cell != NULL) {
              cell->pass++;
              if (stats->type == SEQ_NUCL) cell->pass_nucl++;
              else if (stats->type == SEQ_MITO) cell->pass_mito++;
              else cell->pass_pltd++;
            }

            // Stats for all sequence types

            if (aln->core.pos > last_end) {
              stats->cov += (int64_t) (last_end - last_start);
              last_start = aln->core.pos;
              last_end = qend;
            } else {
              last_end = max(last_end, qend);
            }
            flen = llabs(aln->core.isize);

            // MAPQ 255 means missing unless --mapq-255.
            if (aln->core.qual < 255 || params->mapq255) { stats->mapq_total += aln->core.qual; stats->mapq_n++; }
            stats->qlen_total += qlen;
            // A --frags fragment is a pair of reads spanning it; count it once.
            const bool frag_mate2 = fr != NULL && (aln->core.flag & BAM_FREAD2) != 0;
            if (!frag_mate2) stats->depth_total += qlen;

            at = gc = n = 0;
            if (!params->omit_gc) {
              read_gc(aln, &at, &gc);
              n = qlen - at - gc;
              stats->at += at;
              stats->gc += gc;
              stats->n  += n;
            }

            if (params->peaks != NULL) {
              // A --frags read spans its whole fragment, so use its cut site.
              const hts_pos_t ins = fr != NULL ? quaqc_insertion_site(aln, qend, hdr->target_len[i], params) : -1;
              const int in_peak = fr != NULL ? bed_chr_overlap(peaks_c, ins, ins + 1)
                : bed_chr_overlap(peaks_c, aln->core.pos, qend);
              stats->rip_n += in_peak;
              if (cell != NULL && stats->type == SEQ_NUCL) cell->rip += in_peak;
            }

            // Read stats for nuclear sequences only (nucl_shared)

            if (stats->type == SEQ_NUCL) {
              if (keep_cuts) {
                peak_cuts_add(peak_cuts, i, quaqc_insertion_site(aln, qend, hdr->target_len[i], params));
              }
              if (cell != NULL && sc_tss_n > 0) {
                sc_add_tss(cell, sc_tss, sc_tss_n, quaqc_insertion_site(aln, qend, hdr->target_len[i], params),
                    params->tss_size / 2);
              }
              if (params->tss != NULL) {
                if (params->tss_qlen == 0) {
                  tss_qbeg = aln->core.pos + tn5_fwd;
                  tss_qend = max(qend - tn5_rev, tss_qbeg + 1);
                } else {
                  if (is_pos_strand(aln)) {
                    tss_qbeg = aln->core.pos + tn5_fwd;
                    tss_qend = tss_qbeg + params->tss_qlen / 2 + 1;
                    tss_qbeg = tss_qbeg - params->tss_qlen / 2;
                  } else {
                    tss_qend = qend - tn5_rev;
                    tss_qbeg = tss_qend - (params->tss_qlen / 2 + 1);
                    tss_qend = tss_qend + params->tss_qlen / 2;
                  }
                  if (params->tss_qlen % 2 == 0) {
                    if (is_pos_strand(aln)) {
                      tss_qend--;
                    } else {
                      tss_qbeg++;
                    }
                  }
                }
                tss_qbeg = max(0, tss_qbeg);
                tss_qend = min(tss_qend, hdr->target_len[i]);
                tss_offset = bed_chr_overlap_offset(tss_c, tss_qbeg, tss_qend);
                if (tss_offset != INT_MIN) {
                  add_read_to_tss(results->nucl_shared->tss, params->tss_size, tss_offset, tss_qend - tss_qbeg);
                }
              }
              results->nucl_shared->mapqs[aln->core.qual]++;
              if ((at + gc + n) > 0) {
                // Same as lround(100.0 * gc / total).
                const int64_t gc_t = (int64_t) at + gc + n;
                results->nucl_shared->read_gc[(200 * (int64_t) gc + gc_t) / (2 * gc_t)]++;
              }
              results->nucl_shared->read_sizes[min(qlen, params->qhist_max)]++;
              if (!params->omit_depth && !frag_mate2) {
                add_read_to_depths(aln, qend, depths, results->nucl_shared->depths, params->depth_max);
              }
              if (bedGraph_f != NULL && !(frag_mate2 && params->bg_qlen == 0)) {
                if (params->bg_qlen == 0) {
                  bg_qbeg = aln->core.pos + bg_tn5_fwd;
                  bg_qbeg0 = bg_qbeg;
                  bg_qend = max(qend - bg_tn5_rev, bg_qbeg + 1);
                } else {
                  if (is_pos_strand(aln)) {
                    bg_qbeg = aln->core.pos + bg_tn5_fwd;
                    bg_qend = bg_qbeg + params->bg_qlen / 2 + 1;
                    bg_qbeg = bg_qbeg - params->bg_qlen / 2;
                  } else {
                    bg_qend = qend - bg_tn5_rev;
                    bg_qbeg = bg_qend - (params->bg_qlen / 2 + 1);
                    bg_qend = bg_qend + params->bg_qlen / 2;
                  }
                  // A start that is <= bg_qbeg on either strand and grows with pos.
                  bg_qbeg0 = aln->core.pos + min(bg_tn5_fwd, -bg_tn5_rev) - (params->bg_qlen / 2 + 1);
                  if (params->bg_qlen % 2 == 0) {
                    if (is_pos_strand(aln)) {
                      bg_qend--;
                    } else {
                      bg_qbeg++;
                    }
                  }
                }
                bg_qbeg0 = max(0, bg_qbeg0);
                bg_qbeg = max(0, bg_qbeg);
                bg_qend = min(bg_qend, hdr->target_len[i]);
                add_read_to_bedGraph(bedGraph_f, bedGraph, bg_qbeg0, bg_qbeg, bg_qend, hdr->target_name[i]);
              }
              if (bed_f != NULL) {
                if (params->bed_ins) {
                  const hts_pos_t last = hdr->target_len[i] - 1;
                  const hts_pos_t ins = is_pos_strand(aln) ? aln->core.pos + bed_tn5_fwd : (qend - 1) - bed_tn5_rev;
                  // The window start must be <= the insertion on either strand.
                  const hts_pos_t ins0 = aln->core.pos + min(bed_tn5_fwd, -bed_tn5_rev);
                  add_insertion_to_bed(bed_f, bed, max(0, min(ins0, last)), max(0, min(ins, last)), hdr->target_name[i]);
                } else {
                  bed_qbeg = aln->core.pos;
                  bed_qend = qend;
                  if (is_pos_strand(aln)) {
                    bed_qbeg = max(0, bed_qbeg + bed_tn5_fwd);
                  } else {
                    bed_qend = max(0, bed_qend - bed_tn5_rev);
                  }
                  // Shifted short reads must still give a valid interval.
                  bed_qbeg = min(bed_qbeg, hdr->target_len[i] - 1);
                  bed_qend = min(max(bed_qend, bed_qbeg + 1), hdr->target_len[i]);
                  write_bed6(bed_f, hdr->target_name[i], aln, bed_qbeg, bed_qend);
                }
              }
              if (filt_bam != NULL && sam_write1(filt_bam, hdr, aln) == -1) {
                error(params->qerr, "Failed to write to new BAM '%s'.", filt_bam->fn);
                warn("Giving up on creating new BAM for this sample, continuing with QC.");
                hts_close(filt_bam);
                filt_bam = NULL;
              }
              if (quant != NULL && params->quant_frag) {
                // Once per fragment by its span, or by the read's own alignment if
                // single-end, an orphan, or (as R1) from a pair that is not proper.
                quant_peak_index = -1;
                const bool own = (aln->core.flag & BAM_FPAIRED) == 0 || (aln->core.flag & BAM_FMUNMAP) != 0 ||
                  (!is_proper_mate(aln) && (aln->core.flag & BAM_FREAD1) != 0);
                if (own || is_leftmost_mate(aln)) {
                  const hts_pos_t fend = fr == NULL && !own ? aln->core.pos + llabs(aln->core.isize) : qend;
                  quant_beg = max(0, aln->core.pos + quant_tn5_fwd);
                  quant_end = max(quant_beg + 1, fend - quant_tn5_rev);
                  quant_peak_index = bed_chr_overlap_ret_idx(peaks_c, quant_beg, quant_end);
                }
                if (quant_peak_index >= 0) {
                  quant->counts[file_index][quant_peak_index]++;
                }
              } else if (quant != NULL) {
                if (params->quant_ins) {
                  if (is_pos_strand(aln)) {
                    quant_beg = max(0, aln->core.pos + quant_tn5_fwd);
                  } else {
                    quant_beg = max(0, (qend - 1) - quant_tn5_rev);
                  }
                  quant_end = quant_beg + 1;
                } else {
                  if (is_pos_strand(aln)) {
                    quant_beg = max(0, aln->core.pos + quant_tn5_fwd);
                    quant_end = qend;
                  } else {
                    quant_beg = aln->core.pos;
                    quant_end = max(0, qend - quant_tn5_rev);
                  }
                }
                quant_peak_index = bed_chr_overlap_ret_idx(peaks_c, quant_beg, quant_end);
                if (quant_peak_index >= 0) {
                  quant->counts[file_index][quant_peak_index]++;
                }
              }
            } // END: if (stats->type == SEQ_NUCL)

            // Fragment stats

            if (is_frag_r1(aln)) {
              stats->frags_n++;
              stats->flen_total += flen;
              if (stats->type == SEQ_NUCL) {
                results->nucl_shared->frag_sizes[min(flen, params->fhist_max)]++;
                if (cell != NULL) {
                  cell->frags++;
                  if (flen < 100) cell->nfr++;
                  else if (flen >= 180 && flen <= 247) cell->mono++;
                }
              }
            }

          } // END: if (passes_filters(aln, hdr->target_name[i], qend, params))
        } else if (!listed) {
          // Not from a listed barcode, which takes precedence over the blacklist.
          results->r_not_listed++;
        } else {
          stats->bl_n++; results->r_mapped_bl++;
          if (cell != NULL) cell->excluded++;
        } // END: if (likely(read_is_visible(aln, hdr->target_name[i], qend, params))) {
      } // END: while ((itr_ret = sam_itr_next(bam, itr, aln)) >= 0)
      if (itr_ret < -1) {
        error(params->qerr, "Encountered error reading sample '%s'.", fn);
        goto run_quaqc_end;
      }

      // Once-per-sequence stats

      stats->cov += (int64_t) (last_end - last_start);
      calc_summary_stats(stats, params);

      // Clean up depths struct and add remaining positions to results->nucl_shared

      purge_and_reset_depths(depths, results->nucl_shared->depths, params->depth_max);
      cx_flush(&cx, results->nucl_shared);
      cx.a = -1;
      if (fo.f != NULL) {
        fo_flush(&fo);
        fo.a = -1;
      }
      if (bedGraph_f != NULL) {
        purge_and_reset_bedGraph(bedGraph_f, bedGraph, hdr->target_name[i]);
      }
      if (bed != NULL) {
        purge_and_reset_bed(bed_f, bed, hdr->target_name[i]);
      }

    } else {
      uint64_t m = 0, u;
      if (fr != NULL) {
        while ((itr_ret = frags_next(fr, i, aln)) >= 0) m++;
        if (itr_ret < -1) goto run_quaqc_end;
        frags_unused += (int64_t) m;
      } else {
        hts_idx_get_stat(bam->idx, i, &m, &u);
      }
      stats->bl_n += (int64_t) m;
      // Only the r_mapped_bl total is reported, not per-sequence bl_n.
      results->r_mapped_bl += (int64_t) m;
    } // END: if (use_seq(hdr->target_name[i], params->tseqs))

#ifdef DEBUG0
    print_stats(hdr->target_name[i], stats);
#endif

    if (itr != NULL) sam_itr_destroy(itr);
    itr = NULL;

  } // END: for (int64_t i = 0; i < hdr->n_targets; i++)

  if (fr != NULL) {
    // Every sequence is done, so anything left means a sequence reappeared.
    if (frags_next_tid(fr) != -1) goto run_quaqc_end;
    results->r_mapped = results->r_total = results->r_seen + frags_unused;
    if (frags_skipped(fr) > 0) {
      warn("Skipped %'"PRId64" fragment%s in '%s' on unknown sequences or outside their lengths.",
          frags_skipped(fr), pluralize(frags_skipped(fr)), fn);
    }
  }

  // Combine stats per sequence type

  if (params->tseqs != NULL && (nucl_n + pltd_n + mito_n) == 0) {
    error(params->qerr, "Could not find any of the specified targets in '%s'.", fn);
    goto run_quaqc_end;
  }

  results->nucl = merge_all_stats_by_type(results->seqs, nucl_n, SEQ_NUCL, params);
  results->pltd = merge_all_stats_by_type(results->seqs, pltd_n, SEQ_PLTD, params);
  results->mito = merge_all_stats_by_type(results->seqs, mito_n, SEQ_MITO, params);

  if (wl_tagged > 0 && wl_hit == 0) {
    warn("None of the barcodes in '%s' are in --sc-whitelist (they must match exactly, e.g. including any '-1' suffix).", fn);
  }

  if (bedGraph_f != NULL) {
    // Values were written as counts; scale now that the total is known.
    const bool scale = params->bg_rpm || params->bg_rpm_peaks || params->bg_scale != 1.0;
    const int64_t total = params->bg_rpm ? null_get_filt(results->nucl) :
      results->nucl != NULL ? results->nucl->rip_n : 0;
    const double factor = params->bg_scale * (params->bg_rpm || params->bg_rpm_peaks ?
      1e6 / (double) (total > 0 ? total : 1) : 1.0);
    const int closed = bgzf_close(bedGraph_f);
    bedGraph_f = NULL;
    if (closed < 0) {
      error(params->qerr, "Failed to close bedGraph file for '%s'.", fn);
    } else {
      // The bigWig is made from the unscaled bedGraph, before it is rescaled.
      if (params->bigwig) write_bigwig(fn, bedGraph_fn, hdr, factor, params);
      if (params->bedGraph && scale && rescale_bedGraph(bedGraph_fn, factor, params) < 0) {
        error(params->qerr, "Failed to rescale bedGraph for '%s'.", fn);
      }
    }
  }

  // Calculate extra nuclear sequence-only stats

  if (results->nucl != NULL) {
    if (results->nucl_shared->depths[params->depth_max]) {
      msg("Warning: Some depths likely have been truncated for '%s' (--max-depth)\n", fn);
    }
    if (results->nucl_shared->frag_sizes[params->fhist_max]) {
      msg("Warning: Some fragment sizes likely have been truncated for '%s' (--max-fhist)\n", fn);
    }
    if (results->nucl_shared->read_sizes[params->qhist_max]) {
      msg("Warning: Some read sizes likely have been truncated for '%s' (--max-qhist)\n", fn);
    }
    calc_nucl_shared_stats(results->nucl, results->nucl_shared, params);
  }

  if (sc != NULL) sc_write(sc, fn, params, results);

  // Pass B: MACS3-style no-control peak calling. Totals (nucl->filt_n,
  // nuc_act) are now final; hdr and the BAM index are still open.
  if (params->call_peaks) {
    quaqc_call_peaks(fn, bam, hdr, results, params, params->peaks == NULL, peak_cuts);
  }

  if (params->v) {
    time_t time_end = time(NULL);
    double reads_p = proc_n == 0 ? 0.0 : 100.0 * (double) results->r_filt / (double) proc_n;
    msg("Finished file: %s\n", fn);
    if (proc_n > (1 << 30)) {
      msg("|--> Processed %'.1f B reads, ", (((double) proc_n / 1000.0) / 1000.0) / 1000.0);
    } else if (proc_n > (1 << 20)) {
      msg("|--> Processed %'.1f M reads, ", ((double) proc_n / 1000.0) / 1000.0);
    } else if (proc_n > (1 << 10)) {
      msg("|--> Processed %'.1f K reads, ", (double) proc_n / 1000.0);
    } else {
      msg("|--> Processed %'"PRId64" read%s, ", proc_n, pluralize(proc_n));
    }
    msg("%.1f%% passing filters.\n|--> Time to process: ", reads_p);
    print_time(difftime(time_end, time_start));
    if (filt_bam != NULL) {
      msg("|--> Created filtered BAM: %s\n", filt_bam->fn);
    }
  }

  results->success = true;
  results->bam_out = filt_bam != NULL;

run_quaqc_end:

  if (itr != NULL) sam_itr_destroy(itr);
  peak_cuts_destroy(peak_cuts);
  free(cx.k);
  free(fo.k);
  free(fo.names.s);
  if (fo.f != NULL && bgzf_close(fo.f) < 0) error(params->qerr, "Failed to close fragments file for '%s'.", fn);
  if (bedGraph != NULL) {
    destroy_depths(bedGraph);
    bedGraph = NULL;
    if (bedGraph_f != NULL && bgzf_close(bedGraph_f) < 0) {
      error(params->qerr, "Failed to close bedGraph file for '%s'.", fn);
    }
  }
  if (!params->bedGraph && bedGraph_fn != NULL) remove(bedGraph_fn);
  free(bedGraph_fn);
  sc_destroy(sc);
  frags_close(fr);
  free(stats_tid);
  free(visited);
  free(sc_tss);
  if (depths != NULL) destroy_depths(depths);
  if (hdr != NULL) sam_hdr_destroy(hdr);
  if (aln != NULL) bam_destroy1(aln);
  if (filt_bam != NULL) hts_close(filt_bam);
  if (bed != NULL) {
    destroy_depths(bed);
  }
  if (bed_f != NULL && bgzf_close(bed_f) < 0) {
    error(params->qerr, "Failed to close bed file for '%s'.", fn);
  }

  results->time_end = time(NULL);

}

