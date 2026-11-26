#ifndef PEAKS_H
#define PEAKS_H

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

#include <stdbool.h>
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "quaqc.h"

// Insertion sites recorded during Pass A, one per passing nuclear read.
typedef struct peak_cuts_t peak_cuts_t;
peak_cuts_t *peak_cuts_init(const bam_hdr_t *hdr);
void peak_cuts_add(peak_cuts_t *pc, const int tid, const hts_pos_t cut);
void peak_cuts_destroy(peak_cuts_t *pc);

// MACS3-style, no-control peak calling for one sample (Pass B + emission).
//
// Called from quaqc_run() after the main QC pass (Pass A), with the BAM still
// open + indexed and the per-sequence stats list / nuclear aggregates already
// finalized in results. Takes each nuclear chromosome's insertion sites from
// pc (or, when pc is NULL or lacks one, re-reads it from the BAM), builds a
// Tn5-insertion pileup, computes Poisson p-values against a local lambda,
// applies a genome-wide Benjamini-Hochberg q-value, and writes
// <sample>.narrowPeak.gz (and, if params->peaks_qscore, a -log10(q) bedGraph).
//
// Sets results->peaks_called. When auto_frip is true (no -P peak set was
// given), the called peaks also become the FRiP peak set: results->nucl->rip_n,
// ->frip, ->peaks_n and ->peak_total are filled and results->peaks_auto is set.
// quant population is intentionally left to the caller (see quaqc_run()).
void quaqc_call_peaks(htsFile *bam, bam_hdr_t *hdr, results_t *results,
    const params_t *params, bool auto_frip, peak_cuts_t *pc);

#endif
