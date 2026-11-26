#ifndef BAM_H
#define BAM_H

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

#include "htslib/hts.h"
#include "htslib/sam.h"
#include "quaqc.h"

// bam is NULL with --frags, in which case fn is read as a fragments file.
void quaqc_run(const char *fn, htsFile *bam, results_t *results, const params_t *params, quant_t *quant, const int file_index);

// Shared with peaks.c so Pass B filters reads identically to Pass A.
bool quaqc_read_passes(const bam1_t *aln, const char *seq, const params_t *params,
    hts_pos_t *qend_out, hts_pos_t *qlen_out);
hts_pos_t quaqc_insertion_site(const bam1_t *aln, const hts_pos_t qend,
    const hts_pos_t seqlen, const params_t *params);

#endif
