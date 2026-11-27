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

// TODO: Change pileup title when --chip is used (maybe not a good idea?)

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <time.h>
#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include "htslib/sam.h"
#include "htslib/bgzf.h"
#include "htslib/kstring.h"
#include "bgzio.h"
#include "quaqc.h"
#include "zlib.h"
#include "hash.h"
#define NOCURL
#include "bigWig.h"

#define zero_to_one(N0) ((N0) == 0 ? 1 : (N0))
#define calc_pct(NUM, DEN) (100.0 * (double) (NUM) / (double) (zero_to_one(DEN)))
#define null_get(OBJ, MEM) (((OBJ) != NULL) ? ((OBJ)->MEM) : 0)
#define null_get_all(RES, MEM) (null_get((RES)->nucl, MEM) + null_get((RES)->mito, MEM) + null_get((RES)->pltd, MEM))

// Nuclear fragments sized [lo, hi]; the last bin (all larger sizes) is skipped.
static int64_t frag_class_n(const results_t *r, const params_t *p, const int lo, int hi) {
  int64_t n = 0;
  if (hi > p->fhist_max - 1) hi = p->fhist_max - 1;
  for (int i = lo; i <= hi; i++) n += r->nucl_shared->frag_sizes[i];
  return n;
}

static int64_t frag_hist_n(const results_t *r, const params_t *p) {
  int64_t n = 0;
  for (int i = 0; i <= p->fhist_max; i++) n += r->nucl_shared->frag_sizes[i];
  return n;
}

#define FRAG_NFR   0,   99
#define FRAG_MONO  180, 247
#define FRAG_DI    315, 473
#define FRAG_TRI   558, 615

// Use static buffers instead of dynamic memory

// Utilities ----------------------------------------------------------------------

static char *paste_strings(char *strs[], int size) {
  int total = 0;
  for (int i = 0; i < size; i++) total += strlen(strs[i]);
  char *out = alloc(total + size + 1);
  for (int j = 0, i = 0; i < size; i++) {
    for (int k = 0; k < strlen(strs[i]); k++) {
      out[j++] = strs[i][k] == '\t' ? ' ' : strs[i][k];
    }
    out[j++] = ' ';
  }
  return out;
}

static bool check_if_matching_fn(const char *old, const char *new) {
  bool answer = false;
  char *old_real = realpath(old, NULL);
  char *new_real = realpath(new, NULL);
  if (old_real != NULL && new_real != NULL && strcmp(old_real, new_real) == 0) {
    answer = true;
  }
  free(old_real);
  free(new_real);
  return answer;
}

// Output filename from an input path: optional new directory, optional .bam/.cram
// strip, then new_ext. Avoids basename(3)/dirname(3), which aren't thread-safe.
static char *make_new_fn(const char *old_fn, char *new_dir, char *new_ext, const bool strip) {
  // Split off the basename at the last '/'.
  const char *slash = strrchr(old_fn, '/');
  const char *base  = slash ? slash + 1 : old_fn;

  // As dirname(3): "x.bam" -> ".", "/a/b/x.bam" -> "/a/b", "/x.bam" -> "/".
  const char *dir;
  size_t      dir_len;
  if (new_dir != NULL) {
    dir = new_dir;
    dir_len = strlen(new_dir);
  } else if (slash == NULL) {
    dir = ".";
    dir_len = 1;
  } else if (slash == old_fn) {
    dir = "/";
    dir_len = 1;
  } else {
    dir = old_fn;
    dir_len = (size_t) (slash - old_fn);
  }

  // Trim a BAM/CRAM or fragments file suffix (case-insensitive) if requested.
  size_t base_len = strlen(base);
  if (strip) {
    static const char *sfx[] = { ".cram", ".bam", ".tsv.gz", ".tsv.bgz", ".tsv" };
    for (size_t i = 0; i < sizeof(sfx) / sizeof(sfx[0]); i++) {
      const size_t n = strlen(sfx[i]);
      if (base_len > n && strcasecmp(base + base_len - n, sfx[i]) == 0) {
        base_len -= n;
        break;
      }
    }
  }

  size_t ext_len = strlen(new_ext);
  size_t total   = dir_len + 1 + base_len + ext_len + 1;  // dir/'/'/base/ext/NUL
  char  *new_fn  = alloc(total);
  memcpy(new_fn, dir, dir_len);
  new_fn[dir_len] = '/';
  memcpy(new_fn + dir_len + 1, base, base_len);
  memcpy(new_fn + dir_len + 1 + base_len, new_ext, ext_len);
  new_fn[dir_len + 1 + base_len + ext_len] = '\0';
  return new_fn;
}

// make_new_fn() with the directory resolved, so "out" and "./out" compare equal.
static char *resolve_out_fn(const char *fn) {
  const char *slash = strrchr(fn, '/');
  char *dir = strndup(fn, slash == NULL ? 0 : (size_t) (slash - fn) + 1);
  char *real = realpath(dir[0] == '\0' ? "." : dir, NULL);
  free(dir);
  if (real == NULL) return strdup(fn);
  const char *base = slash == NULL ? fn : slash + 1;
  const size_t n = strlen(real) + strlen(base) + 2;
  char *out = alloc(n);
  snprintf(out, n, "%s/%s", strcmp(real, "/") == 0 ? "" : real, base);
  free(real);
  return out;
}

typedef struct { char *path; const char *kind; int sample; } out_path_t;

static void add_out_path(out_path_t **v, int *n, int *m, char *path, const char *kind, const int sample) {
  if (*n == *m) {
    *m = *m ? 2 * *m : 64;
    out_path_t *tmp = realloc(*v, sizeof(out_path_t) * *m);
    if (tmp == NULL) quit("Out of memory.");
    *v = tmp;
  }
  (*v)[(*n)++] = (out_path_t) { resolve_out_fn(path), kind, sample };
  free(path);
}

// Quits if two outputs, from one sample or from different ones, share a path.
void check_output_paths(char **files, const int n, const params_t *params) {
  out_path_t *v = NULL;
  int v_n = 0, v_m = 0;
  if (params->json != NULL && strcmp(params->json, "-") != 0) {
    add_out_path(&v, &v_n, &v_m, strdup(params->json), "JSON report", -1);
  }
  if (params->quant_f != NULL) {
    add_out_path(&v, &v_n, &v_m, strdup(params->quant_f), "quant table", -1);
  }
  if (params->summary_f != NULL) {
    add_out_path(&v, &v_n, &v_m, strdup(params->summary_f), "summary table", -1);
  }
  for (int i = 0; i < n; i++) {
    const char *fn = files[i];
    if (!params->no_out) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->out_dir, params->out_ext, true), "QC report", i);
    }
    if (params->save) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->keep_dir, params->keep_ext, true), "filtered BAM", i);
    }
    if (params->bedGraph) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->bg_dir, params->bg_ext, true), "bedGraph", i);
    }
    if (params->bigwig) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->bw_dir, params->bw_ext, true), "bigWig", i);
    }
    if (params->bed) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->bed_dir, params->bed_ext, true), "BED file", i);
    }
    if (params->frags_out) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->frags_out_dir, params->frags_out_ext, true), "fragments file", i);
    }
    if (params->sc) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->sc_dir, params->sc_ext, true), "barcode table", i);
    }
    if (params->call_peaks) {
      add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->peaks_dir, params->peaks_ext, true), "narrowPeak file", i);
      if (params->peaks_qscore) {
        add_out_path(&v, &v_n, &v_m, make_new_fn(fn, params->peaks_dir, params->qscore_ext, true), "qscore track", i);
      }
    }
  }
  int d;
  void *h = str_hash_init(NULL, 0, &d);
  for (int i = 0; i < v_n; i++) {
    if (str_hash_add(h, v[i].path) != 0) continue;
    int j = 0;
    while (strcmp(v[j].path, v[i].path) != 0) j++;
    if (v[j].sample == v[i].sample || v[j].sample < 0) {
      quit("The %s and the %s%s%s%s would both be written to '%s'.", v[j].kind, v[i].kind,
          v[i].sample < 0 ? "" : " for '", v[i].sample < 0 ? "" : files[v[i].sample],
          v[i].sample < 0 ? "" : "'", v[i].path);
    }
    quit("The %s for '%s' and the %s for '%s' would both be written to '%s'.",
        v[j].kind, files[v[j].sample], v[i].kind, files[v[i].sample], v[i].path);
  }
  str_hash_destroy(h);
  for (int i = 0; i < v_n; i++) free(v[i].path);
  free(v);
}

static void get_time(time_t time, char *str) {
  struct tm tmv;
  localtime_r(&time, &tmv);
  strftime(str, 128, "%F %T %Z", &tmv);
}

// Shared BGZF thread pool ----------------------------------------------------

static void attach_pool_bgzf(BGZF *fp, const params_t *params) {
  if (fp != NULL && params->tpool.pool != NULL &&
      bgzf_thread_pool(fp, params->tpool.pool, params->tpool.qsize) < 0) {
    warn("Failed to attach thread pool to output, compressing it single-threaded.");
  }
}

static bool is_gz_name(const char *fn) {
  const size_t n = strlen(fn);
  return (n > 3 && strcmp(fn + n - 3, ".gz") == 0) || (n > 4 && strcmp(fn + n - 4, ".bgz") == 0);
}

// BGZF-compressed if fn ends in .gz or .bgz, plain text otherwise.
static BGZF *open_text_out(const char *fn, const bool gz, const params_t *params) {
  BGZF *fp = bgzf_open(fn, gz ? "w" : "wu");
  if (gz) attach_pool_bgzf(fp, params);
  return fp;
}

// --keep ----------------------------------------------------------------------

samFile *init_filtered_bam(bam_hdr_t *hdr, const char *fn, const params_t *params) {
  char *new_fn = make_new_fn(fn, params->keep_dir, params->keep_ext, true);
  if (check_if_matching_fn(fn, new_fn)) {
    error(params->qerr, "New BAM cannot have an identical path as input '%s'.", fn);
    free(new_fn);
    return NULL;
  }
  samFile *new_bam = sam_open(new_fn, "wb");
  if (new_bam == NULL) {
    error(params->qerr, "Cannot create BAM file '%s': %s", new_fn, strerror(errno));
    free(new_fn);
    return NULL;
  }
  if (params->tpool.pool != NULL) {
    htsThreadPool tp = params->tpool;
    if (hts_set_thread_pool(new_bam, &tp) < 0) {
      warn("Failed to attach thread pool to '%s', compressing it single-threaded.", new_fn);
    }
  }
  char *CMD = paste_strings(params->argv, params->argc);
  if (sam_hdr_add_pg(hdr, "quaqc", "VN", QUAQC_VERSION, "CL", CMD, NULL) == -1) {
    goto init_filtered_bam_fail;
  }
  if (sam_hdr_write(new_bam, hdr) == -1) {
    goto init_filtered_bam_fail;
  }
  free(new_fn);
  free(CMD);
  return new_bam;
init_filtered_bam_fail:
  error(params->qerr, "Failed to write to new BAM '%s'.", new_fn);
  free(new_fn);
  free(CMD);
  hts_close(new_bam);
  return NULL;
}

// --bedGraph ----------------------------------------------------------------------

BGZF *init_bedGraph_f(const char *fn, const params_t *params, char **path) {
  char *bg_fn = make_new_fn(fn, params->bg_dir, params->bg_ext, true);
  if (check_if_matching_fn(fn, bg_fn)) {
    error(params->qerr, "bedGraph file cannot have an identical path as input '%s'.", fn);
    free(bg_fn);
    return NULL;
  }
  BGZF *bg = open_text_out(bg_fn, is_gz_name(bg_fn), params);
  if (bg == NULL) {
    error(params->qerr, "Cannot create bedGraph file '%s': %s", bg_fn, strerror(errno));
    free(bg_fn);
    return NULL;
  }
  *path = bg_fn;
  return bg;
}

// Multiplies the value column of a finished bedGraph by factor, in place.
int rescale_bedGraph(const char *path, const double factor, const params_t *params) {
  BGZF *in = bgzf_open(path, "r");
  const size_t tmp_n = strlen(path) + 5;
  char *tmp = alloc(tmp_n);
  snprintf(tmp, tmp_n, "%s.tmp", path);
  BGZF *out = open_text_out(tmp, is_gz_name(path), params);
  if (in == NULL || out == NULL) {
    if (in != NULL) bgzf_close(in);
    if (out != NULL) bgzf_close(out);
    free(tmp);
    return -1;
  }
  kstring_t s = { 0, 0, NULL };
  int ret;
  while ((ret = bgzf_getline(in, '\n', &s)) >= 0) {
    char *tab = strrchr(s.s, '\t');
    if (tab == NULL) continue;
    *tab = '\0';
    // Nine significant digits keep every integer digit of values below 1e9.
    bgzf_printf(out, "%s\t%.9g\n", s.s, strtod(tab + 1, NULL) * factor);
  }
  free(s.s);
  bgzf_close(in);
  const int closed = bgzf_close(out);
  if (ret < -1 || closed < 0 || rename(tmp, path) != 0) {
    remove(tmp);
    free(tmp);
    return -1;
  }
  free(tmp);
  return 0;
}

// --bigWig ----------------------------------------------------------------------

int bigwig_init(void) {
  return bwInit(1 << 17);
}

void bigwig_cleanup(void) {
  bwCleanup();
}

// Plain-text bedGraph to convert when --bigWig is given without --bedGraph.
BGZF *init_bigwig_tmp_f(const char *fn, const params_t *params, char **path) {
  char *bw_fn = make_new_fn(fn, params->bw_dir, params->bw_ext, true);
  const size_t n = strlen(bw_fn) + 14;
  char *tmp = alloc(n);
  snprintf(tmp, n, "%s.tmp.bedGraph", bw_fn);
  free(bw_fn);
  BGZF *bg = open_text_out(tmp, false, params);
  if (bg == NULL) {
    error(params->qerr, "Cannot create temporary file '%s': %s", tmp, strerror(errno));
    free(tmp);
    return NULL;
  }
  *path = tmp;
  return bg;
}

typedef struct {
  bigWigFile_t *bw;
  const char *chrom;
  bool started;
  uint32_t n, beg[4096], end[4096];
  float val[4096];
} bw_buf_t;

static int bw_flush(bw_buf_t *b) {
  if (b->n == 0) return 0;
  int ret;
  if (b->started) {
    ret = bwAppendIntervals(b->bw, b->beg, b->end, b->val, b->n);
  } else {
    const char **c = alloc(sizeof(char *) * b->n);
    for (uint32_t i = 0; i < b->n; i++) c[i] = b->chrom;
    ret = bwAddIntervals(b->bw, c, b->beg, b->end, b->val, b->n);
    free(c);
    b->started = true;
  }
  b->n = 0;
  return ret;
}

static int bw_add(bw_buf_t *b, const uint32_t beg, const uint32_t end, const float val) {
  b->beg[b->n] = beg;
  b->end[b->n] = end;
  b->val[b->n] = val;
  return ++b->n == 4096 ? bw_flush(b) : 0;
}

// Parses one bedGraph line: 1 if read, 0 at the end, -1 on error.
static int bw_read_line(BGZF *in, kstring_t *s, char **chrom, uint32_t *beg, uint32_t *end,
    double *val) {
  const int ret = bgzf_getline(in, '\n', s);
  if (ret == -1) return 0;
  if (ret < -1) return -1;
  char *t1 = strchr(s->s, '\t'), *t2, *t3;
  if (t1 == NULL || (t2 = strchr(t1 + 1, '\t')) == NULL || (t3 = strchr(t2 + 1, '\t')) == NULL) return -1;
  *t1 = '\0';
  *chrom = s->s;
  *beg = (uint32_t) strtoul(t1 + 1, NULL, 10);
  *end = (uint32_t) strtoul(t2 + 1, NULL, 10);
  *val = strtod(t3 + 1, NULL);
  return 1;
}

typedef struct {
  const char *name;
  int tid;
} bw_seq_t;

static int cmp_bw_seq(const void *a, const void *b) {
  return strcmp(((const bw_seq_t *) a)->name, ((const bw_seq_t *) b)->name);
}

// Converts the bedGraph at bg_path, multiplying values by factor. Sequences are
// kept in header order unless there are more than fit in one leaf of the name
// index (32767) and they are not sorted by name; they are then written sorted.
int write_bigwig(const char *fn, const char *bg_path, const bam_hdr_t *hdr, const double factor,
    const params_t *params) {
  char *bw_fn = make_new_fn(fn, params->bw_dir, params->bw_ext, true);
  if (check_if_matching_fn(fn, bw_fn)) {
    error(params->qerr, "bigWig file cannot have an identical path as input '%s'.", fn);
    free(bw_fn);
    return -1;
  }
  const int n = hdr->n_targets;
  bw_seq_t *seqs = alloc(sizeof(bw_seq_t) * (n > 0 ? n : 1));
  bool sorted = true;
  for (int i = 0; i < n; i++) {
    seqs[i] = (bw_seq_t) { hdr->target_name[i], i };
    if (i > 0 && strcmp(seqs[i - 1].name, seqs[i].name) > 0) sorted = false;
  }
  const bool reorder = n > 0x7FFF && !sorted;
  if (reorder) qsort(seqs, n, sizeof(bw_seq_t), cmp_bw_seq);
  const char **names = alloc(sizeof(char *) * (n > 0 ? n : 1));
  uint32_t *lens = alloc(sizeof(uint32_t) * (n > 0 ? n : 1));
  for (int i = 0; i < n; i++) {
    names[i] = seqs[i].name;
    lens[i] = hdr->target_len[seqs[i].tid];
  }
  int ret = -1;
  kstring_t s = { 0, 0, NULL };
  int64_t *off = NULL;
  bw_buf_t *b = alloc(sizeof(bw_buf_t));
  BGZF *in = bgzf_open(bg_path, "r");
  bigWigFile_t *bw = in != NULL ? bwOpen(bw_fn, NULL, "w") : NULL;
  if (bw == NULL || bwCreateHdr(bw, 10) || (bw->cl = bwCreateChromList(names, lens, n)) == NULL ||
      bwWriteHdr(bw)) {
    goto write_bigwig_end;
  }
  b->bw = bw;
  char *chrom;
  uint32_t beg, end;
  double val;
  int r, tid = -1;
  if (!reorder) {
    while ((r = bw_read_line(in, &s, &chrom, &beg, &end, &val)) == 1) {
      if (tid < 0 || strcmp(chrom, hdr->target_name[tid]) != 0) {
        if (bw_flush(b)) goto write_bigwig_end;
        if ((tid = bam_name2id((bam_hdr_t *) hdr, chrom)) < 0) goto write_bigwig_end;
        b->chrom = hdr->target_name[tid];
        b->started = false;
      }
      if (bw_add(b, beg, end, (float) (val * factor))) goto write_bigwig_end;
    }
    if (r < 0 || bw_flush(b)) goto write_bigwig_end;
  } else {
    // Note where each sequence starts, then copy them in name order.
    off = alloc(sizeof(int64_t) * n);
    for (int i = 0; i < n; i++) off[i] = -1;
    int64_t pos = bgzf_tell(in);
    while ((r = bw_read_line(in, &s, &chrom, &beg, &end, &val)) == 1) {
      if (tid < 0 || strcmp(chrom, hdr->target_name[tid]) != 0) {
        if ((tid = bam_name2id((bam_hdr_t *) hdr, chrom)) < 0 || off[tid] >= 0) goto write_bigwig_end;
        off[tid] = pos;
      }
      pos = bgzf_tell(in);
    }
    if (r < 0) goto write_bigwig_end;
    for (int i = 0; i < n; i++) {
      tid = seqs[i].tid;
      if (off[tid] < 0) continue;
      if (bgzf_seek(in, off[tid], SEEK_SET) < 0) goto write_bigwig_end;
      b->chrom = hdr->target_name[tid];
      b->started = false;
      while ((r = bw_read_line(in, &s, &chrom, &beg, &end, &val)) == 1 && strcmp(chrom, b->chrom) == 0) {
        if (bw_add(b, beg, end, (float) (val * factor))) goto write_bigwig_end;
      }
      if (r < 0 || bw_flush(b)) goto write_bigwig_end;
    }
  }
  ret = 0;
write_bigwig_end:
  if (bw != NULL) bwClose(bw);
  if (in != NULL) bgzf_close(in);
  if (ret != 0) {
    error(params->qerr, "Failed to write bigWig file '%s'.", bw_fn);
    remove(bw_fn);
  }
  free(s.s);
  free(off);
  free(b);
  free(seqs);
  free(names);
  free(lens);
  free(bw_fn);
  return ret;
}

// --summary ----------------------------------------------------------------------

// Columns of the summary table: name, MultiQC title, description, and whether
// the value is a count (otherwise a fraction or other number).
static const struct { const char *name, *title, *desc; bool count; } sum_cols[] = {
  { "reads", "Reads", "Total reads in the input", true },
  { "mapped", "Mapped", "Mapped reads", true },
  { "passing_nuclear", "Passing", "Nuclear reads passing all filters", true },
  { "passing_fraction", "Passing frac.", "Fraction of effective reads which are nuclear and pass all filters", false },
  { "duplicate_fraction", "Dups", "Fraction of nuclear reads flagged as duplicates", false },
  { "mito_fraction", "Mito", "Fraction of effective reads on mitochondrial sequences", false },
  { "plastid_fraction", "Plastid", "Fraction of effective reads on plastid sequences", false },
  { "blacklisted_fraction", "Blacklisted", "Fraction of mapped reads not considered (target list, blacklist, read groups or -n)", false },
  { "not_in_whitelist_fraction", "Not in whitelist", "Fraction of mapped reads without a barcode in --sc-whitelist", false },
  { "fragment_size_average", "Frag. size", "Average size of passing nuclear fragments (bp)", false },
  { "nfr_fraction", "NFR", "Fraction of nuclear fragments below 100 bp", false },
  { "mono_to_nfr_ratio", "Mono/NFR", "Mono-nucleosomal (180-247 bp) over nucleosome-free fragments", false },
  { "nrf", "NRF", "Non-redundant fraction of nuclear fragments", false },
  { "pbc1", "PBC1", "PCR bottlenecking coefficient 1", false },
  { "pbc2", "PBC2", "PCR bottlenecking coefficient 2", false },
  { "genome_coverage", "Coverage", "Fraction of the effective nuclear genome covered by passing reads", false },
  { "peaks", "Peaks", "Number of peaks (from --peaks or --call-peaks)", true },
  { "frip", "FRiP", "Fraction of passing nuclear reads in peaks", false },
  { "tss_enrichment", "TSS enrichment", "TSS enrichment score", false },
};
#define SUM_COLS_N ((int) (sizeof(sum_cols) / sizeof(sum_cols[0])))

static void sum_num(kstring_t *s, const bool ok, const double v) {
  if (ok) ksprintf(s, "\t%.6g", v);
  else kputs("\tNA", s);
}

static void sum_int(kstring_t *s, const bool ok, const int64_t v) {
  if (ok) ksprintf(s, "\t%"PRId64, v);
  else kputs("\tNA", s);
}

// One tab-separated row for a sample (results NULL for a failed one).
char *summary_row(const char *fn, const results_t *r, const params_t *params) {
  kstring_t s = { 0, 0, NULL };
  kputs(fn, &s);
  if (r == NULL) {
    for (int i = 0; i < SUM_COLS_N; i++) kputs("\tNA", &s);
    return s.s;
  }
  const int64_t nucl = null_get(r->nucl, reads_n), filt = null_get(r->nucl, filt_n);
  const int64_t all = frag_hist_n(r, params), nfr = frag_class_n(r, params, FRAG_NFR);
  const globals_t *gl = r->nucl_shared;
  const bool peaks = params->peaks != NULL || r->peaks_auto;
  sum_int(&s, true, r->r_total);
  sum_int(&s, true, r->r_mapped);
  sum_int(&s, true, filt);
  sum_num(&s, r->r_seen > 0, (double) filt / (double) r->r_seen);
  sum_num(&s, nucl > 0, (double) null_get(r->nucl, dups_n) / (double) nucl);
  sum_num(&s, r->r_seen > 0, (double) null_get(r->mito, reads_n) / (double) r->r_seen);
  sum_num(&s, r->r_seen > 0, (double) null_get(r->pltd, reads_n) / (double) r->r_seen);
  sum_num(&s, r->r_mapped > 0, (double) r->r_mapped_bl / (double) r->r_mapped);
  sum_num(&s, params->sc_wl != NULL && r->r_mapped > 0, (double) r->r_not_listed / (double) r->r_mapped);
  sum_num(&s, null_get(r->nucl, frags_n) > 0, null_get(r->nucl, avg_flen));
  sum_num(&s, all > 0, (double) nfr / (double) all);
  sum_num(&s, nfr > 0, (double) frag_class_n(r, params, FRAG_MONO) / (double) nfr);
  sum_num(&s, gl->cx_total > 0, (double) gl->cx_distinct / (double) gl->cx_total);
  sum_num(&s, gl->cx_distinct > 0, (double) gl->cx_m1 / (double) gl->cx_distinct);
  sum_num(&s, gl->cx_m2 > 0, (double) gl->cx_m1 / (double) gl->cx_m2);
  sum_num(&s, r->nucl != NULL, params->omit_depth ? null_get(r->nucl, naive_cov) : null_get(r->nucl, genom_cov));
  sum_int(&s, peaks, null_get(r->nucl, peaks_n));
  sum_num(&s, peaks, null_get(r->nucl, frip));
  sum_num(&s, params->tss != NULL, null_get(r->nucl, tes));
  return s.s;
}

// Writes the rows (one per input, in input order) after a MultiQC custom
// content header, so files named *_mqc.tsv are picked up by MultiQC.
int write_summary(const params_t *params, char **rows, const int n) {
  BGZF *f = open_text_out(params->summary_f, is_gz_name(params->summary_f), params);
  if (f == NULL) {
    error(params->qerr, "Cannot create summary table '%s': %s", params->summary_f, strerror(errno));
    return 1;
  }
  kstring_t s = { 0, 0, NULL };
  kputs("# id: 'quaqc'\n# section_name: 'quaqc'\n"
      "# description: 'ATAC-seq quality control metrics from quaqc v" QUAQC_VERSION ".'\n"
      "# plot_type: 'table'\n# pconfig:\n#     id: 'quaqc_summary'\n#     namespace: 'quaqc'\n"
      "# headers:\n", &s);
  for (int i = 0; i < SUM_COLS_N; i++) {
    ksprintf(&s, "#     %s:\n#         title: '%s'\n#         description: '%s'\n", sum_cols[i].name,
        sum_cols[i].title, sum_cols[i].desc);
    kputs(sum_cols[i].count ? "#         format: '{:,.0f}'\n" : "#         format: '{:,.3f}'\n", &s);
  }
  kputs("sample", &s);
  for (int i = 0; i < SUM_COLS_N; i++) ksprintf(&s, "\t%s", sum_cols[i].name);
  kputc('\n', &s);
  int ret = bgzf_write(f, s.s, s.l) < 0;
  for (int i = 0; i < n && !ret; i++) {
    if (rows[i] == NULL) continue;
    ret = bgzf_write(f, rows[i], strlen(rows[i])) < 0 || bgzf_write(f, "\n", 1) < 0;
  }
  free(s.s);
  if (bgzf_close(f) < 0) ret = 1;
  if (ret) error(params->qerr, "Failed to write summary table '%s'.", params->summary_f);
  return ret;
}

// --frags-out ----------------------------------------------------------------------

BGZF *init_frags_out_f(const char *fn, const params_t *params) {
  char *fo_fn = make_new_fn(fn, params->frags_out_dir, params->frags_out_ext, true);
  if (check_if_matching_fn(fn, fo_fn)) {
    error(params->qerr, "Fragments file cannot have an identical path as input '%s'.", fn);
    free(fo_fn);
    return NULL;
  }
  BGZF *fo = open_text_out(fo_fn, is_gz_name(fo_fn), params);
  if (fo == NULL) {
    error(params->qerr, "Cannot create fragments file '%s': %s", fo_fn, strerror(errno));
    free(fo_fn);
    return NULL;
  }
  free(fo_fn);
  return fo;
}

// --bed ----------------------------------------------------------------------

BGZF *init_bed_f(const char *fn, const params_t *params) {
  char *bed_fn = make_new_fn(fn, params->bed_dir, params->bed_ext, true);
  if (check_if_matching_fn(fn, bed_fn)) {
    error(params->qerr, "bed file cannot have an identical path as input '%s'.", fn);
    free(bed_fn);
    return NULL;
  }
  BGZF *bed = open_text_out(bed_fn, is_gz_name(bed_fn), params);
  if (bed == NULL) {
    error(params->qerr, "Cannot create bed file '%s': %s", bed_fn, strerror(errno));
    free(bed_fn);
    return NULL;
  }
  free(bed_fn);
  return bed;
}

// --sc ----------------------------------------------------------------------

// *path receives the file path (caller frees).
BGZF *init_sc_f(const char *fn, const params_t *params, char **path) {
  char *sc_fn = make_new_fn(fn, params->sc_dir, params->sc_ext, true);
  if (check_if_matching_fn(fn, sc_fn)) {
    error(params->qerr, "Barcode table cannot have an identical path as input '%s'.", fn);
    free(sc_fn);
    return NULL;
  }
  BGZF *sc = open_text_out(sc_fn, is_gz_name(sc_fn), params);
  if (sc == NULL) {
    error(params->qerr, "Cannot create barcode table '%s': %s", sc_fn, strerror(errno));
    free(sc_fn);
    return NULL;
  }
  *path = sc_fn;
  return sc;
}

// --call-peaks ----------------------------------------------------------------------

BGZF *init_peaks_f(const char *fn, const params_t *params) {
  char *pk_fn = make_new_fn(fn, params->peaks_dir, params->peaks_ext, true);
  if (check_if_matching_fn(fn, pk_fn)) {
    error(params->qerr, "narrowPeak file cannot have an identical path as input '%s'.", fn);
    free(pk_fn);
    return NULL;
  }
  BGZF *pk = open_text_out(pk_fn, is_gz_name(pk_fn), params);
  if (pk == NULL) {
    error(params->qerr, "Cannot create narrowPeak file '%s': %s", pk_fn, strerror(errno));
    free(pk_fn);
    return NULL;
  }
  free(pk_fn);
  return pk;
}

BGZF *init_qscore_f(const char *fn, const params_t *params) {
  char *qs_fn = make_new_fn(fn, params->peaks_dir, params->qscore_ext, true);
  if (check_if_matching_fn(fn, qs_fn)) {
    error(params->qerr, "qscore file cannot have an identical path as input '%s'.", fn);
    free(qs_fn);
    return NULL;
  }
  BGZF *qs = open_text_out(qs_fn, is_gz_name(qs_fn), params);
  if (qs == NULL) {
    error(params->qerr, "Cannot create qscore file '%s': %s", qs_fn, strerror(errno));
    free(qs_fn);
    return NULL;
  }
  free(qs_fn);
  return qs;
}

// --quant ---------------------------------------------------------------------

void write_quant_table(const params_t *params, const quant_t *quant) {
  bool quant_gz = false;
  union quantf_t {
    FILE   *f;
    gzFile gz;
  } quantf;
  if (strlen(params->quant_f) > 2 && strcmp(params->quant_f + (strlen(params->quant_f) - 3), ".gz") == 0) {
    quant_gz = true;
  }
  if (quant_gz) {
    quantf.gz = gzopen(params->quant_f, "wb");
  } else {
    quantf.f = fopen(params->quant_f, "w");
  }
  if (quant_gz && quantf.gz == NULL) {
    quit("Cannot create file '%s': %s", params->quant_f, strerror(errno));
  } else if (!quant_gz && quantf.f == NULL) {
    quit("Cannot create file '%s': %s", params->quant_f, strerror(errno));
  }
  if (quant_gz) {
    gzputs(quantf.gz, "Peak");
    for (int64_t i = 0; i < quant->file_n; i++) {
      gzprintf(quantf.gz, "\t%s", quant->file_names[i]);
    }
    gzputc(quantf.gz, '\n');
    for (int64_t i = 0; i < quant->peak_n; i++) {
      gzprintf(quantf.gz, "%s", quant->peak_names[i]);
      for (int64_t j = 0; j < quant->file_n; j++) {
        gzprintf(quantf.gz, "\t%"PRId64, quant->counts[j][i]);
      }
      gzputc(quantf.gz, '\n');
    }
  } else {
    fputs("Peak", quantf.f);
    for (int64_t i = 0; i < quant->file_n; i++) {
      fprintf(quantf.f, "\t%s", quant->file_names[i]);
    }
    fputc('\n', quantf.f);
    for (int64_t i = 0; i < quant->peak_n; i++) {
      fprintf(quantf.f, "%s", quant->peak_names[i]);
      for (int64_t j = 0; j < quant->file_n; j++) {
        fprintf(quantf.f, "\t%"PRId64, quant->counts[j][i]);
      }
      fputc('\n', quantf.f);
    }
  }
  if (quant_gz && gzclose(quantf.gz) != Z_OK) {
    int e;
    warn("Failed to close quantification file: %s", gzerror(quantf.gz, &e));
  } else if (!quant_gz && fclose(quantf.f) != 0) {
    warn("Failed to close quantification file: %s", strerror(errno));
  }
}

// --json ----------------------------------------------------------------------

// JSON writes are mutex-serialised in quaqc.c, so a single static buffer is safe.
static const char *json_esc(const char *s) {
  static char buf[16384];
  if (s == NULL) { buf[0] = '\0'; return buf; }
  size_t j = 0;
  for (size_t i = 0; s[i] && j < sizeof(buf) - 3; i++) {
    unsigned char c = (unsigned char) s[i];
    if (c < 0x20) { buf[j++] = '?'; continue; }
    if (c == '"' || c == '\\') buf[j++] = '\\';
    buf[j++] = s[i];
  }
  buf[j] = '\0';
  return buf;
}

// Escaped copy of s for a JSON string, without json_esc()'s length limit.
static char *json_esc_dup(const char *s) {
  char *out = alloc(2 * strlen(s) + 1);
  size_t j = 0;
  for (size_t i = 0; s[i]; i++) {
    unsigned char c = (unsigned char) s[i];
    if (c < 0x20) { out[j++] = '?'; continue; }
    if (c == '"' || c == '\\') out[j++] = '\\';
    out[j++] = s[i];
  }
  out[j] = '\0';
  return out;
}

static bool use_gz = false;
static union fjson_t {
  FILE   *f;
  gzFile  gz;
} fjson;

// gzprintf() fails on output longer than its 8 KB buffer, so format here instead.
static int json_gzprintf(gzFile gz, const char *fmt, ...) {
  char sbuf[1024], *buf = sbuf;
  va_list ap;
  va_start(ap, fmt);
  int len = vsnprintf(sbuf, sizeof(sbuf), fmt, ap);
  va_end(ap);
  if (len < 0) return -1;
  if ((size_t) len >= sizeof(sbuf)) {
    buf = alloc((size_t) len + 1);
    va_start(ap, fmt);
    vsnprintf(buf, (size_t) len + 1, fmt, ap);
    va_end(ap);
  }
  int ret = len == 0 || gzwrite(gz, buf, (unsigned) len) == len ? len : -1;
  if (buf != sbuf) free(buf);
  return ret;
}

#define fjson_write(CON, MSG, ...) do { \
  if (use_gz) { \
    int ret = json_gzprintf(CON.gz, MSG, ##__VA_ARGS__); \
    if (ret < 0) { \
      int e; \
      warn("Could not write JSON: %s", gzerror(CON.gz, &e)); \
      return 1; \
    } \
  } else { \
    int ret = fprintf(CON.f, MSG, ##__VA_ARGS__); \
    if (ret < 0) { \
      warn("Could not write JSON: %s", strerror(errno)); \
      return 1; \
    } \
  } } while (0)

#define strbool(COND) ((COND) ? "true" : "false")

int init_json(const params_t *params) {
  char time_start_str[128];
  get_time(time(NULL), time_start_str);
  char *raw_cmd = paste_strings(params->argv + 1, params->flag_n);
  char *CMD = json_esc_dup(raw_cmd);
  free(raw_cmd);
  if (strlen(params->json) > 2 && strcmp(params->json + (strlen(params->json) - 3), ".gz") == 0) {
    use_gz = true;
  }
  if (use_gz) {
    fjson.gz = gzopen(params->json, "wb");
  } else if (strcmp(params->json, "-") == 0) {
    fjson.f = fdopen(1, "w");
  } else {
    fjson.f = fopen(params->json, "w");
  }
  if (use_gz && fjson.gz == NULL) {
    warn("Cannot create file '%s': %s", params->json, strerror(errno));
    return 1;
  } else if (!use_gz && fjson.f == NULL) {
    warn("Cannot create file '%s': %s", params->json, strerror(errno));
    return 1;
  }

  fjson_write(fjson, "{\n");
  fjson_write(fjson, "  \"quaqc_version\": \"" QUAQC_VERSION "\",\n");
  fjson_write(fjson, "  \"quaqc_run_title\": \"%s\",\n", json_esc(params->title == NULL ? "" : params->title));
  fjson_write(fjson, "  \"quaqc_args\": \"%s\",\n", CMD);
  fjson_write(fjson, "  \"quaqc_time_start\": \"%s\",\n", time_start_str);

  fjson_write(fjson, "  \"quaqc_params\": {\n");
  fjson_write(fjson, "    \"sample_n\": %d,\n", params->argc - 1 - params->flag_n);
  fjson_write(fjson, "    \"target_seqs\": %s,\n", strbool(params->tseqs != NULL));
  fjson_write(fjson, "    \"target_seqs_n\": %d,\n", str_hash_size(params->tseqs));
  fjson_write(fjson, "    \"peak_bed\": %s,\n", strbool(params->peaks != NULL));
  fjson_write(fjson, "    \"peak_bed_n\": %d,\n", params->peaks_n);
  fjson_write(fjson, "    \"tss_bed\": %s,\n", strbool(params->tss != NULL));
  fjson_write(fjson, "    \"tss_bed_n\": %d,\n", params->tss_n);
  fjson_write(fjson, "    \"target_list_bed\": %s,\n", strbool(params->tlist != NULL));
  fjson_write(fjson, "    \"target_list_bed_n\": %d,\n", params->tlist_n);
  fjson_write(fjson, "    \"blacklist_bed\": %s,\n", strbool(params->blist != NULL));
  fjson_write(fjson, "    \"blacklist_bed_n\": %d,\n", params->blist_n);
  fjson_write(fjson, "    \"read_groups\": %s,\n", strbool(params->trg != NULL));
  fjson_write(fjson, "    \"read_groups_n\": %d,\n", params->trg_n);
  fjson_write(fjson, "    \"read_groups_tag\": \"%s\",\n", json_esc(params->rg_tag));
  fjson_write(fjson, "    \"mapq_min\": %d,\n", (int) params->mapq);
  fjson_write(fjson, "    \"alignment_size_min\": %d,\n", (int) params->qlen_min);
  fjson_write(fjson, "    \"alignment_size_max\": %d,\n", (int) params->qlen_max);
  fjson_write(fjson, "    \"fragment_size_min\": %d,\n", (int) params->flen_min);
  fjson_write(fjson, "    \"fragment_size_max\": %d,\n", (int) params->flen_max);
  fjson_write(fjson, "    \"alignment_histogram_max\": %d,\n", params->qhist_max);
  fjson_write(fjson, "    \"fragment_histogram_max\": %d,\n", params->fhist_max);
  fjson_write(fjson, "    \"depth_histogram_max\": %d,\n", params->depth_max);
  fjson_write(fjson, "    \"tss_histogram_size\": %d,\n", params->tss_size);
  fjson_write(fjson, "    \"tss_read_size\": %d,\n", params->tss_qlen);
  fjson_write(fjson, "    \"tss_tn5_shift\": %s,\n", strbool(params->tn5_shift));
  fjson_write(fjson, "    \"use_secondary_alignments\": %s,\n", strbool(params->use_2nd));
  fjson_write(fjson, "    \"use_supplementary_alignments\": %s,\n", strbool(params->use_chi));
  fjson_write(fjson, "    \"use_improper_mates\": %s,\n", strbool(params->use_nomate));
  fjson_write(fjson, "    \"use_duplicates\": %s,\n", strbool(params->use_dups));
  fjson_write(fjson, "    \"no_se\": %s,\n", strbool(params->no_se));
  fjson_write(fjson, "    \"use_dovetails\": %s,\n", strbool(params->use_dovetail));
  fjson_write(fjson, "    \"use_all\": %s,\n", strbool(params->use_all));
  fjson_write(fjson, "    \"no_quaqc_reports\": %s,\n", strbool(params->no_out));
  fjson_write(fjson, "    \"save_filtered_bam\": %s,\n", strbool(params->save));
  fjson_write(fjson, "    \"omit_gc_stats\": %s,\n", strbool(params->omit_gc));
  fjson_write(fjson, "    \"omit_depth_stats\": %s,\n", strbool(params->omit_depth));
  fjson_write(fjson, "    \"bedGraph\": %s,\n", strbool(params->bedGraph));
  fjson_write(fjson, "    \"bedGraph_qlen\": %d,\n", params->bg_qlen);
  fjson_write(fjson, "    \"bedGraph_tn5\": %s,\n", strbool(params->bg_tn5));
  fjson_write(fjson, "    \"bed\": %s,\n", strbool(params->bed));
  fjson_write(fjson, "    \"bed_ins\": %s,\n", strbool(params->bed_ins));
  fjson_write(fjson, "    \"bed_tn5\": %s,\n", strbool(params->bed_tn5));
  fjson_write(fjson, "    \"quant\": %s,\n", strbool(params->quant_f != NULL));
  fjson_write(fjson, "    \"quant_ins\": %s,\n", strbool(params->quant_ins));
  fjson_write(fjson, "    \"quant_tn5\": %s,\n", strbool(params->quant_tn5));
  fjson_write(fjson, "    \"quant_pn\": %s,\n", strbool(params->quant_pn));
  fjson_write(fjson, "    \"call_peaks\": %s,\n", strbool(params->call_peaks));
  fjson_write(fjson, "    \"peaks_qscore\": %s,\n", strbool(params->peaks_qscore));
  fjson_write(fjson, "    \"peaks_extsize\": %d,\n", params->peaks_extsize);
  fjson_write(fjson, "    \"peaks_llocal\": %d,\n", params->peaks_llocal);
  fjson_write(fjson, "    \"peaks_qval\": %g,\n", params->peaks_qval);
  if (params->peaks_gsize > 0) {
    fjson_write(fjson, "    \"peaks_gsize\": %"PRId64",\n", params->peaks_gsize);
  } else {
    fjson_write(fjson, "    \"peaks_gsize\": null,\n");
  }
  fjson_write(fjson, "    \"peaks_min_len\": %d,\n",
      params->peaks_min_len > 0 ? params->peaks_min_len : params->peaks_extsize);
  fjson_write(fjson, "    \"peaks_max_gap\": %d,\n",
      params->peaks_max_gap >= 0 ? params->peaks_max_gap : DEFAULT_PEAKS_MAX_GAP);
  fjson_write(fjson, "    \"peaks_split\": %g,\n", params->peaks_split_prom);
  fjson_write(fjson, "    \"frags\": %s,\n", strbool(params->frags));
  fjson_write(fjson, "    \"frags_out\": %s,\n", strbool(params->frags_out));
  fjson_write(fjson, "    \"frags_tn5_fwd\": %d,\n", params->frags_tn5_fwd);
  fjson_write(fjson, "    \"frags_tn5_rev\": %d,\n", params->frags_tn5_rev);
  fjson_write(fjson, "    \"mapq_255\": %s,\n", strbool(params->mapq255));
  fjson_write(fjson, "    \"quant_frag\": %s,\n", strbool(params->quant_frag));
  fjson_write(fjson, "    \"bedGraph_scale\": %g,\n", params->bg_scale);
  fjson_write(fjson, "    \"bedGraph_rpm\": %s,\n", strbool(params->bg_rpm));
  fjson_write(fjson, "    \"bedGraph_rpm_peaks\": %s,\n", strbool(params->bg_rpm_peaks));
  fjson_write(fjson, "    \"bigWig\": %s,\n", strbool(params->bigwig));
  fjson_write(fjson, "    \"summary\": %s,\n", strbool(params->summary_f != NULL));
  if (params->chrom_sizes != NULL) {
    fjson_write(fjson, "    \"chrom_sizes\": \"%s\",\n", json_esc(params->chrom_sizes));
  } else {
    fjson_write(fjson, "    \"chrom_sizes\": null,\n");
  }
  fjson_write(fjson, "    \"sc\": %s,\n", strbool(params->sc));
  fjson_write(fjson, "    \"sc_tag\": \"%s\",\n", json_esc(params->sc_tag));
  fjson_write(fjson, "    \"sc_min_frags\": %d,\n", params->sc_min_frags);
  if (params->sc_wl_fn != NULL) {
    fjson_write(fjson, "    \"sc_whitelist\": \"%s\",\n", json_esc(params->sc_wl_fn));
  } else {
    fjson_write(fjson, "    \"sc_whitelist\": null,\n");
  }
  fjson_write(fjson, "    \"tn5_fwd\": %d,\n", params->tn5_fwd);
  fjson_write(fjson, "    \"tn5_rev\": %d,\n", params->tn5_rev);
  fjson_write(fjson, "    \"fast_mode\": %s,\n", strbool(params->fast));
  fjson_write(fjson, "    \"low_mem_mode\": %s,\n", strbool(params->low_mem));
  fjson_write(fjson, "    \"lenient_mode\": %s,\n", strbool(params->lenient));
  fjson_write(fjson, "    \"strict_mode\": %s,\n", strbool(params->strict));
  fjson_write(fjson, "    \"nfr_mode\": %s,\n", strbool(params->nfr));
  fjson_write(fjson, "    \"nbr_mode\": %s,\n", strbool(params->nbr));
  fjson_write(fjson, "    \"footprint_mode\": %s,\n", strbool(params->footprint));
  fjson_write(fjson, "    \"chip_mode\": %s,\n", strbool(params->chip));
  fjson_write(fjson, "    \"quit_on_sample_error\": %s,\n", strbool(params->qerr));
  fjson_write(fjson, "    \"verbose\": %s,\n", strbool(params->v));
  fjson_write(fjson, "    \"very_verbose\": %s,\n", strbool(params->vv));
  fjson_write(fjson, "    \"threads_n\": %d\n", params->threads);
  fjson_write(fjson, "  },\n");

  fjson_write(fjson, "  \"quaqc_reports\": [");

  free(CMD);
  return 0;
}

// JSON separator state (first sample, first array element); guarded by a mutex in quaqc.c.
static bool json_first = true, array_first = true;

int append_json_fail(char *fn) {
  if (json_first) {
    fjson_write(fjson, "\n    {\n");
    json_first = false;
  } else {
    fjson_write(fjson, ",\n    {\n");
  }
  fjson_write(fjson, "      \"sample\": \"%s\",\n", json_esc(fn));
  fjson_write(fjson, "      \"status_success\": false,\n");
  fjson_write(fjson, "      \"report\": null\n");
  fjson_write(fjson, "    }");
  return 0;
}

#define fjson_fmt_int_if_first(conn, ii) \
  if (array_first) { \
      fjson_write(conn, " %"PRId64, (int64_t) ii); \
      array_first = false; \
    } else { \
      fjson_write(conn, ", %"PRId64, (int64_t) ii); \
    } \
  }

#define fjson_array_x(con, array, start, end) do { if (!(start == 0 && end == 0)) { \
  array_first = true; \
  for (int j = 0, i = start; i <= end; j++, i++) { \
    if (array[j] > 0) { \
      fjson_fmt_int_if_first(con, i); \
  } } } while (0)

#define fjson_array_y(con, array, start, end) do { if (!(start == 0 && end == 0)) { \
  array_first = true; \
  for (int j = 0, i = start; i <= end; j++, i++) { \
    if (array[j] > 0) { \
      fjson_fmt_int_if_first(con, array[j]); \
  } } } while (0)

int append_json_result(char *fn, results_t *results, const params_t *params) {
  char time_start_str[128], time_end_str[128];
  get_time(results->time_start, time_start_str);
  get_time(results->time_end, time_end_str);
  int eff_total = 0, eff_nucl = 0, eff_mito = 0, eff_pltd = 0;
  stats_t *tmp1, *tmp2 = results->seqs;
  while (tmp2 != NULL) {
    tmp1 = tmp2;
    tmp2 = tmp2->next;
    if (tmp1->actual > 0) {
      eff_total++;
      switch (tmp1->type) {
        case SEQ_NUCL: eff_nucl++; break;
        case SEQ_MITO: eff_mito++; break;
        case SEQ_PLTD: eff_pltd++; break;
      }
    }
  }

  if (json_first) {
    fjson_write(fjson, "\n    {\n");
    json_first = false;
  } else {
    fjson_write(fjson, ",\n    {\n");
  }

  fjson_write(fjson, "      \"sample\": \"%s\",\n", json_esc(fn));
  fjson_write(fjson, "      \"status_success\": true,\n");
  fjson_write(fjson, "      \"report\": {\n");
  fjson_write(fjson, "        \"time_start\": \"%s\",\n", time_start_str);
  fjson_write(fjson, "        \"time_end\": \"%s\",\n", time_end_str);
  fjson_write(fjson, "        \"genome_stats\": {\n");
  fjson_write(fjson, "          \"total\": {\n");
  fjson_write(fjson, "            \"genome_wide\": {\n");
  fjson_write(fjson, "               \"seq_n\": %"PRId64",\n", results->seq_n);
  fjson_write(fjson, "               \"seq_size\": %"PRId64"\n", results->seq_sum);
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"nuclear\": {\n");
  fjson_write(fjson, "              \"seq_n\": %"PRId64",\n", results->nuc_n);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->nuc_sum);
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"mitochondrial\": {\n");
  fjson_write(fjson, "              \"seq_n\": %"PRId64",\n", results->mito_n);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->mito_sum);
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"plastidic\": {\n");
  fjson_write(fjson, "              \"seq_n\": %"PRId64",\n", results->pltd_n);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->pltd_sum);
  fjson_write(fjson, "            }\n");
  fjson_write(fjson, "          },\n");
  fjson_write(fjson, "          \"effective\": {\n");
  fjson_write(fjson, "            \"genome_wide\": {\n");
  fjson_write(fjson, "              \"seq_n\": %d,\n", eff_total);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->seq_act);
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"nuclear\": {\n");
  fjson_write(fjson, "              \"seq_n\": %d,\n", eff_nucl);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->nuc_act);
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"mitochondrial\": {\n");
  fjson_write(fjson, "              \"seq_n\": %d,\n", eff_mito);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->mito_act);
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"plastidic\": {\n");
  fjson_write(fjson, "              \"seq_n\": %d,\n", eff_pltd);
  fjson_write(fjson, "              \"seq_size\": %"PRId64"\n", results->pltd_act);
  fjson_write(fjson, "            }\n");
  fjson_write(fjson, "          }\n");
  fjson_write(fjson, "        },\n");
  fjson_write(fjson, "        \"unfiltered_read_stats\": {\n");
  fjson_write(fjson, "          \"total\": {\n");
  fjson_write(fjson, "            \"reads\": %"PRId64",\n", results->r_total);
  fjson_write(fjson, "            \"unmapped\": %"PRId64",\n", results->r_unmapped);
  fjson_write(fjson, "            \"mapped\": %"PRId64",\n", results->r_mapped);
  fjson_write(fjson, "            \"blacklisted\": %"PRId64",\n", results->r_mapped_bl);
  fjson_write(fjson, "            \"not_in_whitelist\": %"PRId64"\n", results->r_not_listed);
  fjson_write(fjson, "          },\n");
  fjson_write(fjson, "          \"effective\": {\n");
  fjson_write(fjson, "            \"mapped_n\": %"PRId64",\n", results->r_seen);
  fjson_write(fjson, "            \"nuclear\": {\n");
  fjson_write(fjson, "              \"n\": %"PRId64",\n", null_get(results->nucl, reads_n));
  fjson_write(fjson, "              \"duplicated\": %"PRId64",\n", null_get(results->nucl, dups_n));
  fjson_write(fjson, "              \"single_end\": %"PRId64",\n", null_get(results->nucl, se_n));
  fjson_write(fjson, "              \"paired_end\": %"PRId64",\n", null_get(results->nucl, pe_n));
  fjson_write(fjson, "              \"properly_mated\": %"PRId64",\n", null_get(results->nucl, mated_n));
  fjson_write(fjson, "              \"primary_alignments\": %"PRId64",\n", null_get(results->nucl, pri_n));
  fjson_write(fjson, "              \"duplicated_primary_alignments\": %"PRId64",\n", null_get(results->nucl, dups_pri_n));
  double nucl_nfr = (double) (null_get(results->nucl, pri_n) - null_get(results->nucl, dups_pri_n));
  if (null_get(results->nucl, pri_n) != 0) nucl_nfr /= (double) null_get(results->nucl, pri_n);
  fjson_write(fjson, "              \"non_redundant_fraction\": %f,\n", nucl_nfr);
  fjson_write(fjson, "              \"secondary_alignments\": %"PRId64",\n", null_get(results->nucl, sec_n));
  fjson_write(fjson, "              \"supplementary_alignments\": %"PRId64"\n", null_get(results->nucl, sup_n));
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"mitochondrial\": {\n");
  fjson_write(fjson, "              \"n\": %"PRId64",\n", null_get(results->mito, reads_n));
  fjson_write(fjson, "              \"duplicated\": %"PRId64",\n", null_get(results->mito, dups_n));
  fjson_write(fjson, "              \"single_end\": %"PRId64",\n", null_get(results->mito, se_n));
  fjson_write(fjson, "              \"paired_end\": %"PRId64",\n", null_get(results->mito, pe_n));
  fjson_write(fjson, "              \"properly_mated\": %"PRId64",\n", null_get(results->mito, mated_n));
  fjson_write(fjson, "              \"primary_alignments\": %"PRId64",\n", null_get(results->mito, pri_n));
  fjson_write(fjson, "              \"duplicated_primary_alignments\": %"PRId64",\n", null_get(results->mito, dups_pri_n));
  double mito_nfr = (double) (null_get(results->mito, pri_n) - null_get(results->mito, dups_pri_n));
  if (null_get(results->mito, pri_n) != 0) mito_nfr /= (double) null_get(results->mito, pri_n);
  fjson_write(fjson, "              \"non_redundant_fraction\": %f,\n", mito_nfr);
  fjson_write(fjson, "              \"secondary_alignments\": %"PRId64",\n", null_get(results->mito, sec_n));
  fjson_write(fjson, "              \"supplementary_alignments\": %"PRId64"\n", null_get(results->mito, sup_n));
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"plastidic\": {\n");
  fjson_write(fjson, "              \"n\": %"PRId64",\n", null_get(results->pltd, reads_n));
  fjson_write(fjson, "              \"duplicated\": %"PRId64",\n", null_get(results->pltd, dups_n));
  fjson_write(fjson, "              \"single_end\": %"PRId64",\n", null_get(results->pltd, se_n));
  fjson_write(fjson, "              \"paired_end\": %"PRId64",\n", null_get(results->pltd, pe_n));
  fjson_write(fjson, "              \"properly_mated\": %"PRId64",\n", null_get(results->pltd, mated_n));
  fjson_write(fjson, "              \"primary_alignments\": %"PRId64",\n", null_get(results->pltd, pri_n));
  fjson_write(fjson, "              \"duplicated_primary_alignments\": %"PRId64",\n", null_get(results->pltd, dups_pri_n));
  double pltd_nfr = (double) (null_get(results->pltd, pri_n) - null_get(results->pltd, dups_pri_n));
  if (null_get(results->pltd, pri_n) != 0) pltd_nfr /= (double) null_get(results->pltd, pri_n);
  fjson_write(fjson, "              \"non_redundant_fraction\": %f,\n", pltd_nfr);
  fjson_write(fjson, "              \"secondary_alignments\": %"PRId64",\n", null_get(results->pltd, sec_n));
  fjson_write(fjson, "              \"supplementary_alignments\": %"PRId64"\n", null_get(results->pltd, sup_n));
  fjson_write(fjson, "            }\n");
  fjson_write(fjson, "          }\n");
  fjson_write(fjson, "        },\n");
  fjson_write(fjson, "        \"filtered_read_stats\": {\n");
  /* fjson_write(fjson, "          \"mapped_n\": %"PRId64",\n", results->r_filt); */  // Same as filt_n?
  fjson_write(fjson, "          \"nuclear\": {\n");
  fjson_write(fjson, "            \"alignment\": {\n");
  bool warn_qlen = params->qhist_max < params->qlen_max && !!results->nucl_shared->read_sizes[params->qhist_max];
  fjson_write(fjson, "              \"passing_filters\": %"PRId64",\n", null_get(results->nucl, filt_n));
  fjson_write(fjson, "              \"size_average\": %f,\n", null_get(results->nucl, avg_qlen));
  fjson_write(fjson, "              \"addn_stats_are_suspect\": %s,\n", strbool(warn_qlen));
  fjson_write(fjson, "              \"size_min\": %"PRId64",\n", null_get(results->nucl, min_qlen));
  fjson_write(fjson, "              \"size_1st_pctile\": %"PRId64",\n", null_get(results->nucl, pct1_qlen));
  fjson_write(fjson, "              \"size_sd\": %f,\n", null_get(results->nucl, sd_qlen));
  fjson_write(fjson, "              \"size_99th_pctile\": %"PRId64",\n", null_get(results->nucl, pct99_qlen));
  fjson_write(fjson, "              \"size_max\": %"PRId64",\n", null_get(results->nucl, max_qlen));
  fjson_write(fjson, "              \"size_histogram\": {\n");
  fjson_write(fjson, "                \"range\": [ %d, %d ],\n", 0, params->qhist_max);
  fjson_write(fjson, "                \"x\": [");
  fjson_array_x(fjson, results->nucl_shared->read_sizes, 0, params->qhist_max);
  fjson_write(fjson, " ],\n");
  fjson_write(fjson, "                \"y\": [");
  fjson_array_y(fjson, results->nucl_shared->read_sizes, 0, params->qhist_max);
  fjson_write(fjson, " ]\n");
  fjson_write(fjson, "              }\n");
  fjson_write(fjson, "            },\n");
  fjson_write(fjson, "            \"fragment\": {\n");
  bool warn_flen = params->fhist_max < params->flen_max && !!results->nucl_shared->frag_sizes[params->fhist_max];
  fjson_write(fjson, "              \"passing_filters\": %"PRId64",\n", null_get(results->nucl, frags_n));
  fjson_write(fjson, "              \"size_average\": %f,\n", null_get(results->nucl, avg_flen));
  fjson_write(fjson, "              \"addn_stats_are_suspect\": %s,\n", strbool(warn_flen));
  fjson_write(fjson, "              \"size_min\": %"PRId64",\n", null_get(results->nucl, min_flen));
  fjson_write(fjson, "              \"size_1st_pctile\": %"PRId64",\n", null_get(results->nucl, pct1_flen));
  fjson_write(fjson, "              \"size_sd\": %f,\n", null_get(results->nucl, sd_flen));
  fjson_write(fjson, "              \"size_99th_pctile\": %"PRId64",\n", null_get(results->nucl, pct99_flen));
  fjson_write(fjson, "              \"size_max\": %"PRId64",\n", null_get(results->nucl, max_flen));
  {
    const int64_t all = frag_hist_n(results, params);
    const int64_t nfr = frag_class_n(results, params, FRAG_NFR);
    const int64_t mono = frag_class_n(results, params, FRAG_MONO);
    const double d = all > 0 ? (double) all : 1.0;
    fjson_write(fjson, "              \"nucleosome_free_fraction\": %f,\n", (double) nfr / d);
    fjson_write(fjson, "              \"mononucleosome_fraction\": %f,\n", (double) mono / d);
    fjson_write(fjson, "              \"dinucleosome_fraction\": %f,\n", (double) frag_class_n(results, params, FRAG_DI) / d);
    fjson_write(fjson, "              \"trinucleosome_fraction\": %f,\n", (double) frag_class_n(results, params, FRAG_TRI) / d);
    if (nfr > 0) {
      fjson_write(fjson, "              \"mono_to_nfr_ratio\": %f,\n", (double) mono / (double) nfr);
    } else {
      fjson_write(fjson, "              \"mono_to_nfr_ratio\": null,\n");
    }
  }
  fjson_write(fjson, "              \"size_histogram\": {\n");
  fjson_write(fjson, "                \"range\": [ %d, %d ],\n", 0, params->fhist_max);
  fjson_write(fjson, "                \"x\": [");
  fjson_array_x(fjson, results->nucl_shared->frag_sizes, 0, params->fhist_max);
  fjson_write(fjson, " ],\n");
  fjson_write(fjson, "                \"y\": [");
  fjson_array_y(fjson, results->nucl_shared->frag_sizes, 0, params->fhist_max);
  fjson_write(fjson, " ]\n");
  fjson_write(fjson, "              }\n");
  fjson_write(fjson, "            },\n");
  {
    const globals_t *gl = results->nucl_shared;
    fjson_write(fjson, "            \"library_complexity\": {\n");
    fjson_write(fjson, "              \"fragments\": %"PRId64",\n", gl->cx_total);
    fjson_write(fjson, "              \"distinct\": %"PRId64",\n", gl->cx_distinct);
    if (gl->cx_total > 0) {
      fjson_write(fjson, "              \"nrf\": %f,\n", (double) gl->cx_distinct / (double) gl->cx_total);
    } else {
      fjson_write(fjson, "              \"nrf\": null,\n");
    }
    if (gl->cx_distinct > 0) {
      fjson_write(fjson, "              \"pbc1\": %f,\n", (double) gl->cx_m1 / (double) gl->cx_distinct);
    } else {
      fjson_write(fjson, "              \"pbc1\": null,\n");
    }
    if (gl->cx_m2 > 0) {
      fjson_write(fjson, "              \"pbc2\": %f\n", (double) gl->cx_m1 / (double) gl->cx_m2);
    } else {
      fjson_write(fjson, "              \"pbc2\": null\n");
    }
    fjson_write(fjson, "            },\n");
  }
  fjson_write(fjson, "            \"mapq\": {\n");
  fjson_write(fjson, "              \"no_mapq_n\": %d,\n", params->mapq255 ? 0 : results->nucl_shared->mapqs[255]);
  fjson_write(fjson, "              \"score_average\": %f,\n", null_get(results->nucl, avg_mapq2));
  fjson_write(fjson, "              \"score_min\": %"PRId64",\n", null_get(results->nucl, min_mapq));
  fjson_write(fjson, "              \"score_1st_pctile\": %"PRId64",\n", null_get(results->nucl, pct1_mapq));
  fjson_write(fjson, "              \"score_sd\": %f,\n", null_get(results->nucl, sd_mapq));
  fjson_write(fjson, "              \"score_99th_pctile\": %"PRId64",\n", null_get(results->nucl, pct99_mapq));
  fjson_write(fjson, "              \"score_max\": %"PRId64",\n", null_get(results->nucl, max_mapq));
  fjson_write(fjson, "              \"score_histogram\": {\n");
  fjson_write(fjson, "                \"range\": [ 0, 255 ],\n");
  fjson_write(fjson, "                \"x\": [");
  fjson_array_x(fjson, results->nucl_shared->mapqs, 0, 255);
  fjson_write(fjson, " ],\n");
  fjson_write(fjson, "                \"y\": [");
  fjson_array_y(fjson, results->nucl_shared->mapqs, 0, 255);
  fjson_write(fjson, " ]\n");
  fjson_write(fjson, "              }\n");
  fjson_write(fjson, "            },\n");
  double LN_G = (double) null_get(results->nucl, depth_total);
  if (results->nuc_act) LN_G /= results->nuc_act;
  if (params->omit_depth) {
    // Only genome_cov is available (quaqcr expects the depth stats all null).
    fjson_write(fjson, "            \"depth\": {\n");
    fjson_write(fjson, "              \"genome_cov\": %f,\n", null_get(results->nucl, naive_cov));
    fjson_write(fjson, "              \"read_depth_average\": null,\n");
    fjson_write(fjson, "              \"addn_stats_are_suspect\": null,\n");
    fjson_write(fjson, "              \"depths_min\": null,\n");
    fjson_write(fjson, "              \"depths_1st_pctile\": null,\n");
    fjson_write(fjson, "              \"depths_sd\": null,\n");
    fjson_write(fjson, "              \"depths_99th_pctile\": null,\n");
    fjson_write(fjson, "              \"depths_max\": null,\n");
    fjson_write(fjson, "              \"depths_histogram\": null\n");
    fjson_write(fjson, "            },\n");
  } else {
    fjson_write(fjson, "            \"depth\": {\n");
    bool warn_depth = !!results->nucl_shared->depths[params->depth_max];
    fjson_write(fjson, "              \"genome_cov\": %f,\n", null_get(results->nucl, genom_cov));
    if (warn_depth) {
      fjson_write(fjson, "              \"read_depth_average\": %f,\n", LN_G);
    } else {
      fjson_write(fjson, "              \"read_depth_average\": %f,\n", null_get(results->nucl, avg_depth));
    }
    fjson_write(fjson, "              \"addn_stats_are_suspect\": %s,\n", strbool(warn_depth));
    fjson_write(fjson, "              \"depths_min\": %"PRId64",\n", null_get(results->nucl, min_depth));
    fjson_write(fjson, "              \"depths_1st_pctile\": %"PRId64",\n", null_get(results->nucl, pct1_depth));
    fjson_write(fjson, "              \"depths_sd\": %f,\n", null_get(results->nucl, sd_depth));
    fjson_write(fjson, "              \"depths_99th_pctile\": %"PRId64",\n", null_get(results->nucl, pct99_depth));
    fjson_write(fjson, "              \"depths_max\": %"PRId64",\n", null_get(results->nucl, max_depth));
    fjson_write(fjson, "              \"depths_histogram\": {\n");
    fjson_write(fjson, "                \"range\": [ %d, %d ],\n", 0, params->depth_max);
    fjson_write(fjson, "                \"x\": [");
    fjson_array_x(fjson, results->nucl_shared->depths, 0, params->depth_max);
    fjson_write(fjson, " ],\n");
    fjson_write(fjson, "                \"y\": [");
    fjson_array_y(fjson, results->nucl_shared->depths, 0, params->depth_max);
    fjson_write(fjson, " ]\n");
    fjson_write(fjson, "              }\n");
    fjson_write(fjson, "            },\n");
  }
  if (params->omit_gc) {
    fjson_write(fjson, "            \"gc\": null,\n");
  } else {
    fjson_write(fjson, "            \"gc\": {\n");
    fjson_write(fjson, "              \"pct_average\": %f,\n", 100.0 * null_get(results->nucl, gc_pct));
    fjson_write(fjson, "              \"pct_min\": %"PRId64",\n", null_get(results->nucl, min_gc));
    fjson_write(fjson, "              \"pct_1st_pctile\": %"PRId64",\n", null_get(results->nucl, pct1_gc));
    fjson_write(fjson, "              \"pct_sd\": %f,\n", null_get(results->nucl, sd_gc));
    fjson_write(fjson, "              \"pct_99th_pctile\": %"PRId64",\n", null_get(results->nucl, pct99_gc));
    fjson_write(fjson, "              \"pct_max\": %"PRId64",\n", null_get(results->nucl, max_gc));
    fjson_write(fjson, "              \"pct_histogram\": {\n");
    fjson_write(fjson, "                \"range\": [ 0, 100 ],\n");
    fjson_write(fjson, "                \"x\": [");
    fjson_array_x(fjson, results->nucl_shared->read_gc, 0, 100);
    fjson_write(fjson, " ],\n");
    fjson_write(fjson, "                \"y\": [");
    fjson_array_y(fjson, results->nucl_shared->read_gc, 0, 100);
    fjson_write(fjson, " ]\n");
    fjson_write(fjson, "              }\n");
    fjson_write(fjson, "            },\n");
  }
  if (params->peaks == NULL && !results->peaks_auto) {
    fjson_write(fjson, "            \"peaks\": null,\n");
  } else {
    double peaks_cov = calc_pct(null_get(results->nucl, peaks_total), null_get(results->nucl, actual));
    fjson_write(fjson, "            \"peaks\": {\n");
    fjson_write(fjson, "              \"called\": %s,\n", strbool(results->peaks_auto));
    fjson_write(fjson, "              \"n\": %d,\n", null_get(results->nucl, peaks_n));
    fjson_write(fjson, "              \"coverage\": %f,\n", peaks_cov / 100.0);
    fjson_write(fjson, "              \"fraction_of_reads_in_peaks\": %f\n", null_get(results->nucl, frip));
    fjson_write(fjson, "            },\n");
  }
  if (params->tss == NULL) {
    fjson_write(fjson, "            \"tss\": null\n");
    fjson_write(fjson, "          },\n");
  } else {
    fjson_write(fjson, "            \"tss\": {\n");
    fjson_write(fjson, "              \"n\": %d,\n", null_get(results->nucl, tss_n));
    fjson_write(fjson, "              \"tss_enrichment_score\": %f,\n", null_get(results->nucl, tes));
    fjson_write(fjson, "              \"tss_pileup\": {\n");
    int tss_min = params->tss_size / 2;
    int tss_max = params->tss_size - tss_min - 1;
    fjson_write(fjson, "                \"range\": [ %d, %d ],\n", -(tss_min), tss_max);
    fjson_write(fjson, "                \"x\": [");
    fjson_array_x(fjson, results->nucl_shared->tss, -(tss_min), tss_max);
    fjson_write(fjson, " ],\n");
    fjson_write(fjson, "                \"y\": [");
    fjson_array_y(fjson, results->nucl_shared->tss, -(tss_min), tss_max);
    fjson_write(fjson, " ]\n");
    fjson_write(fjson, "              }\n");
    fjson_write(fjson, "            }\n");
    fjson_write(fjson, "          },\n");
  }
  // So, what can I print for these guys:
  // - Basics: reads_n, dups_n, dups_pri_n, se_n, pe_n, un_n, pri_n, sec_n, sup_n, mated_n, filt_n, frags_n
  // - Advanced: nrf, gc_pct, avg_flen, avg_qlen, avg_cov, naive_cov, avg_mapq
  fjson_write(fjson, "          \"mitochondrial\": {\n");
  fjson_write(fjson, "            \"alignments_passing_filters\": %"PRId64",\n", null_get(results->mito, filt_n));
  fjson_write(fjson, "            \"alignment_size_average\": %f,\n", null_get(results->mito, avg_qlen));
  fjson_write(fjson, "            \"read_depth_average\": %f,\n", null_get(results->mito, avg_cov));
  fjson_write(fjson, "            \"fragments_passing_filters\": %"PRId64",\n", null_get(results->mito, frags_n));
  fjson_write(fjson, "            \"fragment_size_average\": %f,\n", null_get(results->mito, avg_flen));
  fjson_write(fjson, "            \"mapq_score_average\": %f,\n", null_get(results->mito, avg_mapq));
  fjson_write(fjson, "            \"gc_pct_average\": %f\n", 100.0 * null_get(results->mito, gc_pct));
  fjson_write(fjson, "          },\n");
  fjson_write(fjson, "          \"plastidic\": {\n");
  fjson_write(fjson, "            \"alignments_passing_filters\": %"PRId64",\n", null_get(results->pltd, filt_n));
  fjson_write(fjson, "            \"alignment_size_average\": %f,\n", null_get(results->pltd, avg_qlen));
  fjson_write(fjson, "            \"read_depth_average\": %f,\n", null_get(results->pltd, avg_cov));
  fjson_write(fjson, "            \"fragments_passing_filters\": %"PRId64",\n", null_get(results->pltd, frags_n));
  fjson_write(fjson, "            \"fragment_size_average\": %f,\n", null_get(results->pltd, avg_flen));
  fjson_write(fjson, "            \"mapq_score_average\": %f,\n", null_get(results->pltd, avg_mapq));
  fjson_write(fjson, "            \"gc_pct_average\": %f\n", 100.0 * null_get(results->pltd, gc_pct));
  fjson_write(fjson, "          }\n");
  fjson_write(fjson, "        },\n");
  fjson_write(fjson, "        \"sequences\": [");
  bool seq_first = true;
  for (const stats_t *s = results->seqs; s != NULL; s = s->next) {
    if (s->reads_n + s->bl_n == 0) continue;
    static const char *type_names[] = { "nuclear", "plastidic", "mitochondrial" };
    fjson_write(fjson, "%s\n          {\n", seq_first ? "" : ",");
    seq_first = false;
    fjson_write(fjson, "            \"name\": \"%s\",\n",
        json_esc(results->seq_names != NULL ? results->seq_names[s->id] : ""));
    fjson_write(fjson, "            \"type\": \"%s\",\n", type_names[s->type]);
    fjson_write(fjson, "            \"size\": %"PRId64",\n", s->size);
    fjson_write(fjson, "            \"effective_size\": %"PRId64",\n", s->actual);
    fjson_write(fjson, "            \"reads\": %"PRId64",\n", s->reads_n);
    fjson_write(fjson, "            \"blacklisted\": %"PRId64",\n", s->bl_n);
    fjson_write(fjson, "            \"duplicated\": %"PRId64",\n", s->dups_n);
    fjson_write(fjson, "            \"passing_filters\": %"PRId64",\n", s->filt_n);
    fjson_write(fjson, "            \"fragments_passing_filters\": %"PRId64",\n", s->frags_n);
    fjson_write(fjson, "            \"coverage\": %f,\n", s->naive_cov);
    fjson_write(fjson, "            \"read_depth_average\": %f\n", s->avg_cov);
    fjson_write(fjson, "          }");
  }
  fjson_write(fjson, "%s],\n", seq_first ? " " : "\n        ");
  if (params->sc) {
    fjson_write(fjson, "        \"barcodes\": {\n");
    fjson_write(fjson, "          \"file\": \"%s\",\n", json_esc(results->sc_fn != NULL ? results->sc_fn : ""));
    fjson_write(fjson, "          \"seen\": %"PRId64",\n", results->sc_seen);
    fjson_write(fjson, "          \"written\": %"PRId64",\n", results->sc_written);
    fjson_write(fjson, "          \"reads_without_tag\": %"PRId64"\n", results->sc_untagged);
    fjson_write(fjson, "        }\n");
  } else {
    fjson_write(fjson, "        \"barcodes\": null\n");
  }
  fjson_write(fjson, "      }\n");
  fjson_write(fjson, "    }");
  return 0;
}

int finish_json(void) {
  char time_end_str[128];
  get_time(time(NULL), time_end_str);
  long bytes = get_mem();
  fjson_write(fjson, "\n  ],\n  \"quaqc_time_end\": \"%s\",\n", time_end_str);
  fjson_write(fjson, "  \"quaqc_max_bytes\": %ld\n}\n", bytes);
  if (use_gz && gzclose(fjson.gz) != Z_OK) {
    int e;
    warn("Failed to close JSON file: %s", gzerror(fjson.gz, &e));
    return 1;
  } else if (!use_gz && fclose(fjson.f) != 0) {
    warn("Failed to close JSON file: %s", strerror(errno));
    return 1;
  }
  return 0;
}

// QC report ----------------------------------------------------------------------

static void print_centered(char *text, int width, FILE *con) {
  int tlen = (int) strlen(text);
  int pad = width - tlen;
  if (pad < 0) pad = 0;
  int pad_left = pad / 2;
  int pad_right = pad_left + pad % 2;
  fprintf(con, "%*.*s%s%*.s", pad_left, pad_left, " ", text, pad_right, " ");
}

static void repeat_wchar(char *wc, int width, FILE *con) {
  for (int i = 0; i < width; i++) {
    fprintf(con, "%s", wc);
  }
}

static void print_in_sbox(char *text, int width, FILE *con) {
  fprintf(con, "%s", "\u250C");
  repeat_wchar("\u2500", width - 2, con);
  fprintf(con, "%s", "\u2510");
  fputc('\n', con);
  fprintf(con, "%s", "\u2502");
  print_centered(text, width - 2, con);
  fprintf(con, "%s", "\u2502");
  fputc('\n', con);
  fprintf(con, "%s", "\u2514");
  repeat_wchar("\u2500", width - 2, con);
  fprintf(con, "%s", "\u2518");
  fputc('\n', con);
}

void fprint_time(const time_t s, FILE *con) {
  if (s > 7200) {
    fprintf(con, "%'.2f hours\n", ((double) s / 60.0) / 60.0);
  } else if (s > 120) {
    fprintf(con, "%'.2f minutes\n", (double) s / 60.0);
  } else {
    fprintf(con, "%'ld second%s\n", s, pluralize(s));
  }
}

#define bool2str(COND) (COND ? "yes" : "no")
#define printWS(N, CON) do { for (int i = 0; i < N; i++) fputc(' ', CON); }  while(0)

int print_results(char *fn, results_t *results, const params_t *params) {
  char time_start_str[128], time_end_str[128];
  time_t time_diff = difftime(results->time_end, results->time_start);
  get_time(results->time_start, time_start_str);
  get_time(results->time_end, time_end_str);
  // Make the strip a user option?
  char *new_fn = make_new_fn(fn, params->out_dir, params->out_ext, true); 
  if (check_if_matching_fn(fn, new_fn)) {
    error(params->qerr, "QC output cannot have an identical path as input '%s'.", fn);
    free(new_fn);
    return 1;
  }
  char *CMD = paste_strings(params->argv + 1, params->flag_n);
  FILE *fout = fopen(new_fn, "w");
  if (fout == NULL) {
    char errbuf[1024];
    strerror_r(errno, errbuf, 1024);
    warn("Failed to create QC output '%s'.", new_fn);
    warn("%s.", errbuf);
    free(new_fn);
    free(CMD);
    return 1;
  }

  int WS = 2;

  print_centered("quaqc v"QUAQC_VERSION, 60, fout);
  fputc('\n', fout);
  repeat_wchar("\u2550", 60, fout);
  fputc('\n', fout);
  fputc('\n', fout);

  printWS(WS, fout);
  fprintf(fout, "Run title: %s\n", params->title == NULL ? "" : params->title);
  printWS(WS, fout);
  fprintf(fout, "Input file for this report: %s\n", fn);
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Command arguments used: %s\n", CMD);
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Time of run start: %s\n", time_start_str);
  printWS(WS, fout);
  fprintf(fout, "Time of run end:   %s\n", time_end_str);
  printWS(WS, fout);
  fprintf(fout, "Time elapsed:      ");
  fprint_time(time_diff, fout);
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Target names specified:                    %s\n", bool2str(params->tseqs != NULL));
  printWS(WS, fout);
  fprintf(fout, "Target BED provided:                       %s\n", bool2str(params->tlist != NULL));
  printWS(WS, fout);
  fprintf(fout, "Blacklist BED provided:                    %s\n", bool2str(params->blist != NULL));
  printWS(WS, fout);
  fprintf(fout, "Read groups specified:                     %s\n", bool2str(params->trg != NULL));
  printWS(WS, fout);
  fprintf(fout, "Include secondary alignments:              %s\n", bool2str(params->use_2nd));
  printWS(WS, fout);
  fprintf(fout, "Include chimeric read alignments:          %s\n", bool2str(params->use_chi));
  printWS(WS, fout);
  fprintf(fout, "Include PE alignments with improper mate:  %s\n", bool2str(params->use_nomate));
  printWS(WS, fout);
  fprintf(fout, "Include duplicate alignments:              %s\n", bool2str(params->use_dups));
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Minimum MAPQ:               %'10d\n", params->mapq);
  printWS(WS, fout);
  fprintf(fout, "Minimum alignment size:     %'10"PRId64"\n", params->qlen_min);
  printWS(WS, fout);
  fprintf(fout, "Maximum alignment size:     %'10"PRId64"\n", params->qlen_max);
  printWS(WS, fout);
  fprintf(fout, "Minimum fragment size:      %'10"PRId64"\n", params->flen_min);
  printWS(WS, fout);
  fprintf(fout, "Maximum fragment size:      %'10"PRId64"\n", params->flen_max);
  /* fprintf(fout, "Maximum read depth:         %'10d\n", params->depth_max); */
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Peak count in BED:          %'10d\n", params->peaks_n);
  printWS(WS, fout);
  fprintf(fout, "TSS count in BED:           %'10d\n", params->tss_n);
  printWS(WS, fout);
  fprintf(fout, "Target list count in BED:   %'10d\n", params->tlist_n);
  printWS(WS, fout);
  fprintf(fout, "Blacklist count in BED:     %'10d\n", params->blist_n);
  printWS(WS, fout);
  fprintf(fout, "Read group count in file:   %'10d\n", params->trg_n);
  fputc('\n', fout);
  if (params->qhist_max < params->qlen_max) {
    printWS(WS, fout);
    fprintf(fout, "Warning: Alignment size stats may be incorrect ([--max-qhist] < [--max-qlen])\n");
  }
  if (params->fhist_max < params->flen_max) {
    printWS(WS, fout);
    fprintf(fout, "Warning: Fragment size stats may be incorrect ([--max-fhist] < [--max-flen])\n");
  }
  if (params->qhist_max < params->qlen_max || params->fhist_max < params->flen_max) {
    fputc('\n', fout);
  }

  print_in_sbox("Target genome stats", 60, fout);
  fputc('\n', fout);

  printWS(WS, fout);
  fprintf(fout, "Total sequences:                %'14"PRId64"\n", results->seq_n);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Nuclear sequences:          %'14"PRId64"\n", results->nuc_n);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Mitochondrial sequences:    %'14"PRId64"\n", results->mito_n);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " Plastid sequences:          %'14"PRId64"\n", results->pltd_n);
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Total genome size:              %'14"PRId64"\n", results->seq_sum);
  double nucl_pct = calc_pct(results->nuc_sum, results->seq_sum);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Nuclear genome size:        %'14"PRId64" (%'.1f%%)\n", results->nuc_sum, nucl_pct);
  double mito_pct = calc_pct(results->mito_sum, results->seq_sum);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Mitochondrial genome size:  %'14"PRId64" (%'.1f%%)\n", results->mito_sum, mito_pct);
  double pltd_pct = calc_pct(results->pltd_sum, results->seq_sum);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " Plastid genome size:        %'14"PRId64" (%'.1f%%)\n", results->pltd_sum, pltd_pct);
  fputc('\n', fout);
  double nucl_act_pct = calc_pct(results->nuc_act, results->seq_sum);
  printWS(WS, fout);
  fprintf(fout, "Effective nuclear genome size:  %'14"PRId64" (%'.1f%%)\n", results->nuc_act, nucl_act_pct);
  fputc('\n', fout);

  print_in_sbox("Total read stats", 60, fout);
  fputc('\n', fout);

  printWS(WS, fout);
  fprintf(fout, "Total reads:                    %'14"PRId64"\n", results->r_total);
  double map_pct = calc_pct(results->r_mapped, results->r_total);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Mapped:                     %'14"PRId64" (%'.1f%%)\n", results->r_mapped, map_pct);
  double unm_pct = calc_pct(results->r_unmapped, results->r_total);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " Unmapped:                   %'14"PRId64" (%'.1f%%)\n", results->r_unmapped, unm_pct);
  fputc('\n', fout);
  double eff_n_pct = calc_pct(results->r_seen, results->r_total);
  printWS(WS, fout);
  fprintf(fout, "Effective reads:                %'14"PRId64" (%'.1f%%)\n", results->r_seen, eff_n_pct);
  int64_t nucl_n = null_get(results->nucl, reads_n);
  double nucl_n_pct = calc_pct(nucl_n, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u252C\u2500");
  fprintf(fout, " Nuclear:                    %'14"PRId64" (%'.1f%%)\n", nucl_n, nucl_n_pct);
  int64_t nucl_dup = null_get(results->nucl, dups_n);
  double nucl_dup_pct = calc_pct(nucl_dup, null_get(results->nucl, reads_n));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2502\u2514\u2500");
  fprintf(fout, " Duplicated:                 %'14"PRId64" (%'.1f%%)\n", nucl_dup, nucl_dup_pct);
  int64_t mito_n = null_get(results->mito, reads_n);
  double mito_n_pct = calc_pct(mito_n, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u252C\u2500");
  fprintf(fout, " Mitochondrial:              %'14"PRId64" (%'.1f%%)\n", mito_n, mito_n_pct);
  int64_t mito_dup = null_get(results->mito, dups_n);
  double mito_dup_pct = calc_pct(mito_dup, null_get(results->mito, reads_n));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2502\u2514\u2500");
  fprintf(fout, " Duplicated:                 %'14"PRId64" (%'.1f%%)\n", mito_dup, mito_dup_pct);
  int64_t pltd_n = null_get(results->pltd, reads_n);
  double pltd_n_pct = calc_pct(pltd_n, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u252C\u2500");
  fprintf(fout, " Plastid:                    %'14"PRId64" (%'.1f%%)\n", pltd_n, pltd_n_pct);
  int64_t pltd_dup = null_get(results->pltd, dups_n);
  double pltd_dup_pct = calc_pct(pltd_dup, null_get(results->pltd, reads_n));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2502\u2514\u2500");
  fprintf(fout, " Duplicated:                 %'14"PRId64" (%'.1f%%)\n", pltd_dup, pltd_dup_pct);
  int64_t se_total = null_get_all(results, se_n);
  double se_pct = calc_pct(se_total, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " SE reads:                   %'14"PRId64" (%'.1f%%)\n", se_total, se_pct);
  int64_t pe_total = null_get_all(results, pe_n);
  double pe_pct = calc_pct(pe_total, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u252C\u2500");
  fprintf(fout, " PE reads:                   %'14"PRId64" (%'.1f%%)\n", pe_total, pe_pct);
  int64_t pe_mated = null_get_all(results, mated_n);
  double pe_mated_pct = calc_pct(pe_mated, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2502\u2514\u2500");
  fprintf(fout, " Properly mated:             %'14"PRId64" (%'.1f%%)\n", pe_mated, pe_mated_pct);
  int64_t pri_total = null_get_all(results, pri_n);
  double pri_pct = calc_pct(pri_total, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u252C\u2500");
  fprintf(fout, " Primary alignments:         %'14"PRId64" (%'.1f%%)\n", pri_total, pri_pct);
  int64_t pri_dedup_total = pri_total - null_get_all(results, dups_pri_n);
  double pri_dedup_pct = calc_pct(pri_dedup_total, pri_total);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2502\u2514\u2500");
  fprintf(fout, " Non redundant fraction:     %'14"PRId64" (%'.1f%%)\n", pri_dedup_total, pri_dedup_pct);
  int64_t sec_total = null_get_all(results, sec_n);
  double sec_pct = calc_pct(sec_total, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Secondary alignments:       %'14"PRId64" (%'.1f%%)\n", sec_total, sec_pct);
  int64_t sup_total = null_get_all(results, sup_n);
  double sup_pct = calc_pct(sup_total, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " Supplementary alignments:   %'14"PRId64" (%'.1f%%)\n", sup_total, sup_pct);
  fputc('\n', fout);
  if (params->sc_wl != NULL) {
    printWS(WS, fout);
    fprintf(fout, "Reads not in --sc-whitelist:    %'14"PRId64" (%'.1f%%)\n", results->r_not_listed,
        calc_pct(results->r_not_listed, results->r_seen));
    fputc('\n', fout);
  }

  if (params->sc) {
    print_in_sbox("Per-barcode stats", 60, fout);
    fputc('\n', fout);
    printWS(WS, fout);
    fprintf(fout, "Barcodes seen:                  %'14"PRId64"\n", results->sc_seen);
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500");
    fprintf(fout, " %-28s%'14"PRId64"\n", "Written (--sc-min-frags):", results->sc_written);
    printWS(WS, fout);
    fprintf(fout, "Reads without %.2s tag:           %'14"PRId64" (%'.1f%%)\n", params->sc_tag,
        results->sc_untagged, calc_pct(results->sc_untagged, results->r_seen));
    fputc('\n', fout);
  }

  print_in_sbox("Nuclear read stats after filtering", 60, fout);
  fputc('\n', fout);

  double filt_pct = calc_pct(null_get(results->nucl, filt_n), results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "Reads passing filters:          %'14"PRId64" (%'.1f%%)\n", null_get(results->nucl, filt_n), filt_pct);
  fputc('\n', fout);
  bool warn_qlen = params->qhist_max < params->qlen_max && !!results->nucl_shared->read_sizes[params->qhist_max];
  printWS(WS, fout);
  fprintf(fout, "Alignment size\n");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Min:                        %'14"PRId64"%s\n", null_get(results->nucl, min_qlen), warn_qlen ? "     (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " 1st pctile:                 %'14"PRId64"%s\n", null_get(results->nucl, pct1_qlen), warn_qlen ? "     (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Average:                    %'18.3f\n", null_get(results->nucl, avg_qlen));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " SD:                         %'18.3f%s\n", null_get(results->nucl, sd_qlen), warn_qlen ? " (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " 99th pctile:                %'14"PRId64"%s\n", null_get(results->nucl, pct99_qlen), warn_qlen ? "     (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " Max:                        %'14"PRId64"%s\n", null_get(results->nucl, max_qlen), warn_qlen ? "     (!)" : "");
  fputc('\n', fout);
  if (warn_qlen) {
    printWS(WS, fout);
    fprintf(fout, "(!) Note: Alignment size stats likely have been truncated.\n");
    printWS(WS, fout);
    fprintf(fout, "(!)       Try increasing --max-qhist.\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2500\u2500\u25Ba");
    fprintf(fout, " Max filter size:            %'14"PRId64" (--max-qlen)\n", params->qlen_max);
    printWS(WS, fout);
    fprintf(fout, "%s", "\u252C\u2500\u25Ba");
    fprintf(fout, " Max histogram size:         %'14d (--max-qhist)\n", params->qhist_max);
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500\u25Ba");
    fprintf(fout, " Max recorded size:         %'14"PRId64"\n", null_get(results->nucl, max_qlen));
    fputc('\n', fout);
  }
  printWS(WS, fout);
  fprintf(fout, "Fragments passing filters:      %'14"PRId64"\n", null_get(results->nucl, frags_n));
  fputc('\n', fout);
  bool warn_flen = params->fhist_max < params->flen_max && !!results->nucl_shared->frag_sizes[params->fhist_max];
  printWS(WS, fout);
  fprintf(fout, "Fragment size\n");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Min:                        %'14"PRId64"%s\n", null_get(results->nucl, min_flen), warn_flen ? "     (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " 1st pctile:                 %'14"PRId64"%s\n", null_get(results->nucl, pct1_flen), warn_flen ? "     (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Average:                    %'18.3f\n", null_get(results->nucl, avg_flen));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " SD:                         %'18.3f%s\n", null_get(results->nucl, sd_flen), warn_flen ? " (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " 99th pctile:                %'14"PRId64"%s\n", null_get(results->nucl, pct99_flen), warn_flen ? "     (!)" : "");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " Max:                        %'14"PRId64"%s\n", null_get(results->nucl, max_flen), warn_flen ? "     (!)" : "");
  fputc('\n', fout);
  if (warn_flen) {
    printWS(WS, fout);
    fprintf(fout, "(!) Note: Fragment size stats likely have been truncated.\n");
    printWS(WS, fout);
    fprintf(fout, "(!)       Try increasing --max-fhist.\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2500\u2500\u25Ba");
    fprintf(fout, " Max filter size:            %'14"PRId64" (--max-flen)\n", params->flen_max);
    printWS(WS, fout);
    fprintf(fout, "%s", "\u252C\u2500\u25Ba");
    fprintf(fout, " Max histogram size:         %'14d (--max-fhist)\n", params->fhist_max);
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500\u25Ba");
    fprintf(fout, " Max recorded size:         %'14"PRId64"\n", null_get(results->nucl, max_flen));
    fputc('\n', fout);
  }
  const int64_t fr_all = frag_hist_n(results, params);
  const int64_t fr_nfr = frag_class_n(results, params, FRAG_NFR);
  const int64_t fr_mono = frag_class_n(results, params, FRAG_MONO);
  const int64_t fr_di = frag_class_n(results, params, FRAG_DI);
  const int64_t fr_tri = frag_class_n(results, params, FRAG_TRI);
  printWS(WS, fout);
  fprintf(fout, "Fragment size classes\n");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " %-28s%'14"PRId64" (%'.1f%%)\n", "Nucleosome-free (<100):", fr_nfr, calc_pct(fr_nfr, fr_all));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " %-28s%'14"PRId64" (%'.1f%%)\n", "Mono-nucleosome (180-247):", fr_mono, calc_pct(fr_mono, fr_all));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " %-28s%'14"PRId64" (%'.1f%%)\n", "Di-nucleosome (315-473):", fr_di, calc_pct(fr_di, fr_all));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " %-28s%'14"PRId64" (%'.1f%%)\n", "Tri-nucleosome (558-615):", fr_tri, calc_pct(fr_tri, fr_all));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  if (fr_nfr > 0) {
    fprintf(fout, " %-28s%'18.3f\n", "Mono/NFR ratio:", (double) fr_mono / (double) fr_nfr);
  } else {
    fprintf(fout, " %-28s%14s\n", "Mono/NFR ratio:", "---");
  }
  fputc('\n', fout);
  const globals_t *gl = results->nucl_shared;
  printWS(WS, fout);
  fprintf(fout, "Library complexity\n");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " %-28s%'14"PRId64"\n", "Fragments incl. duplicates:", gl->cx_total);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " %-28s%'14"PRId64"\n", "Distinct fragments:", gl->cx_distinct);
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  if (gl->cx_total > 0) {
    fprintf(fout, " %-28s%'18.3f\n", "NRF (by position):", (double) gl->cx_distinct / (double) gl->cx_total);
  } else {
    fprintf(fout, " %-28s%14s\n", "NRF (by position):", "---");
  }
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  if (gl->cx_distinct > 0) {
    fprintf(fout, " %-28s%'18.3f\n", "PBC1:", (double) gl->cx_m1 / (double) gl->cx_distinct);
  } else {
    fprintf(fout, " %-28s%14s\n", "PBC1:", "---");
  }
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  if (gl->cx_m2 > 0) {
    fprintf(fout, " %-28s%'18.3f\n", "PBC2:", (double) gl->cx_m1 / (double) gl->cx_m2);
  } else {
    fprintf(fout, " %-28s%14s\n", "PBC2:", "---");
  }
  fputc('\n', fout);
  // Without the depth histogram, coverage comes from the bases read spans cover.
  printWS(WS, fout);
  fprintf(fout, "Genome coverage:                %'18.3f%%\n", 100.0 * (params->omit_depth
        ? null_get(results->nucl, naive_cov) : null_get(results->nucl, genom_cov)));
  fputc('\n', fout);
  double LN_G = (double) null_get(results->nucl, depth_total);
  if (results->nuc_act) LN_G /= results->nuc_act;
  if (params->omit_depth) {
    printWS(WS, fout);
    fprintf(fout, "Read depth\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Min:                                   ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 1st pctile:                            ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Average:                    %'18.3f\n", LN_G);
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " SD:                                    ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 99th pctile:                           ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500");
    fprintf(fout, " Max:                                   ---\n");
    fputc('\n', fout);
    printWS(WS, fout);
    fprintf(fout, "(!) Note: Read depth stats omitted. (--omit-depth)\n");
  } else {
    bool warn_depth = !!results->nucl_shared->depths[params->depth_max];
    printWS(WS, fout);
    fprintf(fout, "Read depth\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Min:                        %'14"PRId64"%s\n", null_get(results->nucl, min_depth), warn_depth ? "     (!)" : "");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 1st pctile:                 %'14"PRId64"%s\n", null_get(results->nucl, pct1_depth), warn_depth ? "     (!)" : "");
    // I think I should still prefer avg_depth over LN/G when I have it,
    // since LN/G is probably less robust to --target-list problems.
    if (warn_depth) {
      printWS(WS, fout);
      fprintf(fout, "%s", "\u251C\u2500\u2500");
      fprintf(fout, " Average:                    %'18.3f\n", LN_G);
    } else {
      printWS(WS, fout);
      fprintf(fout, "%s", "\u251C\u2500\u2500");
      fprintf(fout, " Average:                    %'18.3f\n", null_get(results->nucl, avg_depth));
    }
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " SD:                         %'18.3f%s\n", null_get(results->nucl, sd_depth), warn_depth ? " (!)" : "");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 99th pctile:                %'14"PRId64"%s\n", null_get(results->nucl, pct99_depth), warn_depth ? "     (!)" : "");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500");
    fprintf(fout, " Max:                        %'14"PRId64"%s\n", null_get(results->nucl, max_depth), warn_depth ? "     (!)" : "");
    if (warn_depth) {
      fputc('\n', fout);
      printWS(WS, fout);
      fprintf(fout, "(!) Note: Read depth stats likely have been truncated.\n");
      printWS(WS, fout);
      fprintf(fout, "(!)       Try increasing --max-depth.\n");
      printWS(WS, fout);
      fprintf(fout, "%s", "\u252C\u2500\u25Ba");
      fprintf(fout, " Max allowed depth:          %'14d (--max-depth)\n", params->depth_max);
      printWS(WS, fout);
      fprintf(fout, "%s", "\u2514\u2500\u2500\u25Ba");
      fprintf(fout, " Max recorded depth:        %'14"PRId64"\n", null_get(results->nucl, max_depth));
    }
  }
  fputc('\n', fout);
  int no_mapq = params->mapq255 ? 0 : results->nucl_shared->mapqs[255];
  double no_mapq_pct = calc_pct(no_mapq, results->r_seen);
  printWS(WS, fout);
  fprintf(fout, "Alignment MAPQ\n");
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Min:                        %'14"PRId64"\n", null_get(results->nucl, min_mapq));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " 1st pctile:                 %'14"PRId64"\n", null_get(results->nucl, pct1_mapq));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Average:                    %'18.3f\n", null_get(results->nucl, avg_mapq2));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " SD:                         %'18.3f\n", null_get(results->nucl, sd_mapq));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " 99th pctile:                %'14"PRId64"\n", null_get(results->nucl, pct99_mapq));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u251C\u2500\u2500");
  fprintf(fout, " Max:                        %'14"PRId64"\n", null_get(results->nucl, max_mapq));
  printWS(WS, fout);
  fprintf(fout, "%s", "\u2514\u2500\u2500");
  fprintf(fout, " MAPQ missing:               %'14d (%'.1f%%)\n", no_mapq, no_mapq_pct);
  fputc('\n', fout);
  if (params->omit_gc) {
    printWS(WS, fout);
    fprintf(fout, "Alignment GC\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Min:                                   ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 1st pctile:                            ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Average:                               ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " SD:                                    ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 99th pctile:                           ---\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500");
    fprintf(fout, " Max:                                   ---\n");
    fputc('\n', fout);
    printWS(WS, fout);
    fprintf(fout, "(!) Note: GC stats omitted. (--omit-gc)\n");
  } else {
    printWS(WS, fout);
    fprintf(fout, "Alignment GC\n");
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Min:                        %'14"PRId64"%%\n", null_get(results->nucl, min_gc));
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 1st pctile:                 %'14"PRId64"%%\n", null_get(results->nucl, pct1_gc));
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " Average:                    %'18.3f%%\n", 100.0 * null_get(results->nucl, gc_pct));
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " SD:                         %'18.3f%%\n", null_get(results->nucl, sd_gc));
    printWS(WS, fout);
    fprintf(fout, "%s", "\u251C\u2500\u2500");
    fprintf(fout, " 99th pctile:                %'14"PRId64"%%\n", null_get(results->nucl, pct99_gc));
    printWS(WS, fout);
    fprintf(fout, "%s", "\u2514\u2500\u2500");
    fprintf(fout, " Max:                        %'14"PRId64"%%\n", null_get(results->nucl, max_gc));
  }
  fputc('\n', fout);
  if (params->peaks == NULL && results->peaks_auto) {
    // Peaks were called by quaqc (--call-peaks, no --peaks); report the
    // called set rather than an input BED.
    printWS(WS, fout);
    fprintf(fout, "Number of peaks (called):       %'14"PRId64"\n", results->peaks_called);
    double peaks_cov = calc_pct(null_get(results->nucl, peaks_total), null_get(results->nucl, actual));
    printWS(WS, fout);
    fprintf(fout, "Peak coverage:                  %18.3f%%\n", peaks_cov);
    printWS(WS, fout);
    fprintf(fout, "Fraction of reads in peaks:     %'18.3f%%\n", 100.0 * null_get(results->nucl, frip));
  } else {
    int peaks_n = params->peaks_n;
    int peaks_nuc_n = null_get(results->nucl, peaks_n);
    double peaks_nuc_pct = calc_pct(peaks_nuc_n, peaks_n);
    printWS(WS, fout);
    fprintf(fout, "Number of peaks:                %'14d (%'.1f%%)\n", peaks_nuc_n, peaks_nuc_pct);
    double peaks_cov = calc_pct(null_get(results->nucl, peaks_total), null_get(results->nucl, actual));
    printWS(WS, fout);
    fprintf(fout, "Peak coverage:                  %18.3f%%\n", peaks_cov);
    if (params->peaks == NULL) {
      printWS(WS, fout);
      fprintf(fout, "Fraction of reads in peaks:                ---\n");
    } else {
      printWS(WS, fout);
      fprintf(fout, "Fraction of reads in peaks:     %'18.3f%%\n", 100.0 * null_get(results->nucl, frip));
    }
  }
  fputc('\n', fout);
  int tss_n = params->tss_n;
  int tss_nuc_n = null_get(results->nucl, tss_n);
  double tss_nuc_pct = calc_pct(tss_nuc_n, tss_n);
  printWS(WS, fout);
  fprintf(fout, "Number of TSSs:                 %'14d (%'.1f%%)\n", tss_nuc_n, tss_nuc_pct);
  if (params->tss == NULL) {
    printWS(WS, fout);
    fprintf(fout, "TSS enrichment score:                      ---\n");
  } else {
    printWS(WS, fout);
    fprintf(fout, "TSS enrichment score:           %'18.3f\n", null_get(results->nucl, tes));
  }
  fputc('\n', fout);
  printWS(WS, fout);
  fprintf(fout, "Note: Min/max and percentile stats are always printed\n");
  printWS(WS, fout);
  fprintf(fout, "      as integers.\n");
  fputc('\n', fout);

  /*
  print_in_sbox("Alignment size histogram", 80, fout);
  fputc('\n', fout);

  print_in_sbox("Fragment size histogram", 80, fout);
  fputc('\n', fout);

  print_in_sbox("Alignment MAPQ histogram", 80, fout);
  fputc('\n', fout);

  print_in_sbox("GC content histogram", 80, fout);
  fputc('\n', fout);

  print_in_sbox("Read depth histogram", 80, fout);
  fputc('\n', fout);

  print_in_sbox("TSS read pileup", 80, fout);
  fputc('\n', fout);
  */

  repeat_wchar("\u2550", 60, fout);
  fputc('\n', fout);
  print_centered("End of quaqc report", 60, fout);
  fputc('\n', fout);

  fclose(fout);
  if (params->v) fprintf(stderr, "|--> Created QC output: %s\n", new_fn);
  free(new_fn);
  free(CMD);
  return 0;
}

