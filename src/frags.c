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

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "htslib/bgzf.h"
#include "htslib/kstring.h"
#include "htslib/khash.h"
#include "frags.h"

KHASH_MAP_INIT_STR(fseq, int)

struct frags_t {
  BGZF *fp;
  const char *fn;
  const params_t *params;
  const bam_hdr_t *hdr;
  khash_t(fseq) *seqs;
  bool *done;
  kstring_t line, bc;
  bool pending, eof, err;
  int p_tid, last_tid;
  hts_pos_t p_beg, p_end, last_beg;
  int64_t p_count, emitted, skipped, line_n;
};

// Splits a tab-delimited line in place; returns the number of fields.
static int split_tabs(char *s, char **fields, const int max) {
  int n = 0;
  while (n < max) {
    fields[n++] = s;
    char *t = strchr(s, '\t');
    if (t == NULL) break;
    *t = '\0';
    s = t + 1;
  }
  return n;
}

static BGZF *open_text(const char *fn, const params_t *params) {
  BGZF *fp = bgzf_open(fn, "r");
  if (fp == NULL) return NULL;
  if (params->tpool.pool != NULL && bgzf_compression(fp) == 2) {
    bgzf_thread_pool(fp, params->tpool.pool, params->tpool.qsize);
  }
  return fp;
}

// Header from name/length pairs (first two columns of --chrom-sizes or .fai).
static bam_hdr_t *header_from_sizes(const char *fn, const params_t *params) {
  BGZF *fp = open_text(fn, params);
  if (fp == NULL) {
    error(params->qerr, "Failed to open --chrom-sizes file '%s'.", fn);
    return NULL;
  }
  bam_hdr_t *h = bam_hdr_init();
  khash_t(fseq) *seen = kh_init(fseq);
  kstring_t s = { 0, 0, NULL };
  int m = 0, ret;
  char *f[3];
  while ((ret = bgzf_getline(fp, '\n', &s)) >= 0) {
    if (s.l == 0 || s.s[0] == '#') continue;
    if (split_tabs(s.s, f, 3) < 2) {
      error(params->qerr, "Expected name and length columns in '%s'.", fn);
      goto fail;
    }
    long long len = strtoll(f[1], NULL, 10);
    if (len <= 0 || len > UINT32_MAX) {
      error(params->qerr, "Bad length for '%s' in '%s'.", f[0], fn);
      goto fail;
    }
    int absent;
    kh_put(fseq, seen, f[0], &absent);
    if (!absent) {
      error(params->qerr, "Duplicate sequence '%s' in '%s'.", f[0], fn);
      goto fail;
    }
    if (h->n_targets == m) {
      m = m ? 2 * m : 64;
      h->target_name = realloc(h->target_name, m * sizeof(char *));
      h->target_len = realloc(h->target_len, m * sizeof(uint32_t));
      if (h->target_name == NULL || h->target_len == NULL) quit("Out of memory.");
    }
    h->target_name[h->n_targets] = strdup(f[0]);
    h->target_len[h->n_targets] = (uint32_t) len;
    // The hash key must outlive this line.
    kh_key(seen, kh_get(fseq, seen, f[0])) = h->target_name[h->n_targets];
    h->n_targets++;
  }
  if (ret < -1) {
    error(params->qerr, "Failed to read '%s'.", fn);
    goto fail;
  }
  kh_destroy(fseq, seen);
  free(s.s);
  bgzf_close(fp);
  return h;
fail:
  kh_destroy(fseq, seen);
  free(s.s);
  bgzf_close(fp);
  bam_hdr_destroy(h);
  return NULL;
}

// Header from a pre-scan: sequences in order of appearance, lengths from the
// largest fragment end.
static bam_hdr_t *header_from_scan(const char *fn, const params_t *params) {
  BGZF *fp = open_text(fn, params);
  if (fp == NULL) return NULL;
  bam_hdr_t *h = bam_hdr_init();
  khash_t(fseq) *seen = kh_init(fseq);
  kstring_t s = { 0, 0, NULL };
  int m = 0, ret;
  char *f[3];
  while ((ret = bgzf_getline(fp, '\n', &s)) >= 0) {
    if (s.l == 0 || s.s[0] == '#') continue;
    if (split_tabs(s.s, f, 3) < 3) continue;
    // Lines read_line() would skip (e.g. an unprefixed header) add no sequence.
    long long beg = strtoll(f[1], NULL, 10), end = strtoll(f[2], NULL, 10);
    if (beg < 0 || end <= beg) continue;
    int absent;
    khint_t k = kh_put(fseq, seen, f[0], &absent);
    if (absent) {
      if (h->n_targets == m) {
        m = m ? 2 * m : 64;
        h->target_name = realloc(h->target_name, m * sizeof(char *));
        h->target_len = realloc(h->target_len, m * sizeof(uint32_t));
        if (h->target_name == NULL || h->target_len == NULL) quit("Out of memory.");
      }
      h->target_name[h->n_targets] = strdup(f[0]);
      h->target_len[h->n_targets] = 0;
      kh_key(seen, k) = h->target_name[h->n_targets];
      kh_val(seen, k) = h->n_targets++;
    }
    uint32_t *len = &h->target_len[kh_val(seen, k)];
    if (end > *len && end <= UINT32_MAX) *len = (uint32_t) end;
  }
  kh_destroy(fseq, seen);
  free(s.s);
  bgzf_close(fp);
  if (ret < -1) {
    error(params->qerr, "Failed to read '%s'.", fn);
    bam_hdr_destroy(h);
    return NULL;
  }
  return h;
}

frags_t *frags_open(const char *fn, const params_t *params, bam_hdr_t **hdr) {
  bam_hdr_t *h;
  if (params->chrom_sizes != NULL) {
    h = header_from_sizes(params->chrom_sizes, params);
  } else {
    warn("No --chrom-sizes given, so sequence lengths for '%s' are taken from its largest fragment ends.", fn);
    h = header_from_scan(fn, params);
  }
  if (h == NULL) return NULL;
  frags_t *f = alloc(sizeof(frags_t));
  f->fp = open_text(fn, params);
  if (f->fp == NULL) {
    error(params->qerr, "Failed to open fragments file '%s'.", fn);
    free(f);
    bam_hdr_destroy(h);
    return NULL;
  }
  f->fn = fn;
  f->params = params;
  f->hdr = h;
  f->seqs = kh_init(fseq);
  for (int i = 0; i < h->n_targets; i++) {
    int absent;
    khint_t k = kh_put(fseq, f->seqs, h->target_name[i], &absent);
    kh_val(f->seqs, k) = i;
  }
  f->done = alloc(sizeof(bool) * (h->n_targets > 0 ? h->n_targets : 1));
  f->last_tid = -1;
  *hdr = h;
  return f;
}

// Reads and parses the next usable line into the pending fragment.
static void read_line(frags_t *f) {
  char *fl[5];
  int ret;
  while ((ret = bgzf_getline(f->fp, '\n', &f->line)) >= 0) {
    f->line_n++;
    if (f->line.l == 0 || f->line.s[0] == '#') continue;
    const int n = split_tabs(f->line.s, fl, 5);
    if (n < 3) {
      error(f->params->qerr, "Line %"PRId64" of '%s' has fewer than 3 columns.", f->line_n, f->fn);
      f->err = true;
      return;
    }
    khint_t k = kh_get(fseq, f->seqs, fl[0]);
    const hts_pos_t beg = strtoll(fl[1], NULL, 10), end = strtoll(fl[2], NULL, 10);
    if (k == kh_end(f->seqs) || beg < 0 || end <= beg ||
        end > (hts_pos_t) f->hdr->target_len[kh_val(f->seqs, k)]) {
      f->skipped++;
      continue;
    }
    const int tid = kh_val(f->seqs, k);
    if (tid == f->last_tid && beg < f->last_beg) {
      error(f->params->qerr, "'%s' is not sorted by position (line %"PRId64").", f->fn, f->line_n);
      f->err = true;
      return;
    }
    f->last_tid = tid;
    f->last_beg = beg;
    f->p_tid = tid;
    f->p_beg = beg;
    f->p_end = end;
    f->bc.l = 0;
    if (n >= 4 && fl[3][0] != '\0' && strcmp(fl[3], ".") != 0) kputs(fl[3], &f->bc);
    f->p_count = n >= 5 ? strtoll(fl[4], NULL, 10) : 1;
    if (f->p_count > MAX_FRAGS_COUNT) {
      error(f->params->qerr, "Line %"PRId64" of '%s' has a count larger than %d.", f->line_n, f->fn, MAX_FRAGS_COUNT);
      f->err = true;
      return;
    }
    if (f->p_count < 1) f->p_count = 1;
    f->emitted = 0;
    f->pending = true;
    return;
  }
  if (ret < -1) {
    error(f->params->qerr, "Failed to read '%s'.", f->fn);
    f->err = true;
  }
  f->eof = true;
}

int frags_next_tid(frags_t *f) {
  if (!f->pending && !f->eof && !f->err) read_line(f);
  if (f->err) return -2;
  if (!f->pending) return -1;
  if (f->done[f->p_tid]) {
    error(f->params->qerr, "'%s' is not sorted: '%s' appears more than once.", f->fn,
        f->hdr->target_name[f->p_tid]);
    f->err = true;
    return -2;
  }
  return f->p_tid;
}

int frags_next(frags_t *f, const int tid, bam1_t *aln) {
  if (!f->pending && !f->eof && !f->err) read_line(f);
  if (f->err) return -2;
  if (!f->pending || f->p_tid != tid) {
    f->done[tid] = true;
    return -1;
  }
  const hts_pos_t len = f->p_end - f->p_beg;
  // The template length (fragment size) restores the --frags-tn5 shift.
  const hts_pos_t tn5 = f->params->frags_tn5_fwd + f->params->frags_tn5_rev;
  if (f->emitted == 0) {
    const char *qname = f->bc.l > 0 ? f->bc.s : "frag";
    const uint32_t cigar = bam_cigar_gen(len, BAM_CMATCH);
    const size_t l_aux = f->bc.l > 0 ? f->bc.l + 4 : 0;
    if (bam_set1(aln, strlen(qname), qname, 0, tid, f->p_beg, 255, 1, &cigar,
          tid, f->p_beg, len + tn5, 0, NULL, NULL, l_aux) < 0 ||
        (f->bc.l > 0 && bam_aux_append(aln, f->params->sc_tag, 'Z', (int) f->bc.l + 1,
          (const uint8_t *) f->bc.s) < 0)) {
      error(f->params->qerr, "Failed to build a record from '%s' (line %"PRId64").", f->fn, f->line_n);
      f->err = true;
      return -2;
    }
  }
  // Even records are the forward mate (left insertion), odd the reverse mate
  // (right insertion); pairs after the first are duplicates.
  const bool rev = f->emitted % 2 == 1;
  aln->core.flag = BAM_FPAIRED | BAM_FPROPER_PAIR |
    (rev ? BAM_FREVERSE | BAM_FREAD2 : BAM_FMREVERSE | BAM_FREAD1) |
    (f->emitted >= 2 ? BAM_FDUP : 0);
  aln->core.isize = rev ? -(len + tn5) : len + tn5;
  if (++f->emitted == 2 * f->p_count) f->pending = false;
  return 0;
}

int64_t frags_skipped(const frags_t *f) {
  return f->skipped;
}

void frags_close(frags_t *f) {
  if (f == NULL) return;
  bgzf_close(f->fp);
  kh_destroy(fseq, f->seqs);
  free(f->done);
  free(f->line.s);
  free(f->bc.s);
  free(f);
}
