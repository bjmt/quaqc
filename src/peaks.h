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

// MACS3-style no-control peak calling for one sample, after Pass A. Uses the
// insertion sites in pc (re-reading the BAM where it has none) and writes
// <sample>.narrowPeak.gz, plus a -log10(q) bedGraph with --peaks-qscore.
// Sets results->peaks_called; with auto_frip the peaks also drive FRiP.
void quaqc_call_peaks(const char *fn, htsFile *bam, bam_hdr_t *hdr, results_t *results,
    const params_t *params, bool auto_frip, peak_cuts_t *pc);

#endif
