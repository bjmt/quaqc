#ifndef FRAGS_H
#define FRAGS_H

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

// Fragments file input (--frags): chrom, start, end[, barcode[, count]],
// 0-based half-open with Tn5-adjusted ends, as written by Cell Ranger.

#include <stdbool.h>
#include "htslib/sam.h"
#include "quaqc.h"

typedef struct frags_t frags_t;

// Opens fn and builds its header from --chrom-sizes, or from a pre-scan of
// the file (lengths from the largest fragment end) when none was given.
frags_t *frags_open(const char *fn, const params_t *params, bam_hdr_t **hdr);

// Sequence of the next unread fragment, -1 at the end of the file, or -2 if
// the file is unsorted (that sequence was already finished).
int frags_next_tid(frags_t *f);

// Next synthetic record on sequence tid: a proper pair per fragment (+ one
// per extra count, flagged duplicate). Returns 0, -1 when done, or -2 on error.
int frags_next(frags_t *f, const int tid, bam1_t *aln);

// Lines skipped because their sequence is unknown or out of bounds.
int64_t frags_skipped(const frags_t *f);

void frags_close(frags_t *f);

#endif
