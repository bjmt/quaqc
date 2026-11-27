#ifndef OUTPUT_H
#define OUTPUT_H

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

#include "quaqc.h"
#include "htslib/bgzf.h"

samFile *init_filtered_bam(bam_hdr_t *hdr, const char *fn, const params_t *params);

int print_results(char *fn, results_t *results, const params_t *params);

int init_json(const params_t *params);

int finish_json(void);

int append_json_fail(char *fn);

int append_json_result(char *fn, results_t *results, const params_t *params);

BGZF *init_bedGraph_f(const char *fn, const params_t *params, char **path);
int rescale_bedGraph(const char *path, const double factor, const params_t *params);
char *summary_row(const char *fn, const results_t *r, const params_t *params);
int write_summary(const params_t *params, char **rows, const int n);
int bigwig_init(void);
void bigwig_cleanup(void);
BGZF *init_bigwig_tmp_f(const char *fn, const params_t *params, char **path);
int write_bigwig(const char *fn, const char *bg_path, const bam_hdr_t *hdr, const double factor,
    const params_t *params);
BGZF *init_frags_out_f(const char *fn, const params_t *params);

BGZF *init_bed_f(const char *fn, const params_t *params);
BGZF *init_sc_f(const char *fn, const params_t *params, char **path);

BGZF *init_peaks_f(const char *fn, const params_t *params);

BGZF *init_qscore_f(const char *fn, const params_t *params);

void write_quant_table(const params_t *params, const quant_t *quant);

void check_output_paths(char **files, const int n, const params_t *params);

#endif
