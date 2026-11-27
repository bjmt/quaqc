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

// Consider getting rid of --use-chimeric?
//
// > One nucleosome = (145-)147 bp
// > Linker DNA between nucleosomes = 5-60 bp (avg 33 bp) (other sources say 20-90?)
// > Therefore, one nucleosome + linker = 180 bp (360, 540, 720, 900)
//
// A note on coordinates:
// - BED is 0-based, half open [0, 1)
// - SAM is 1-based, closed [1, 1]
// - BAM is 0-based, half open [0, 1) (at least that's what bam_endpos() returns)
//
// Additional metrics ideas.
// - Base composition along reads
// - Average base qualities along reads
// - C->T/G->A conversion rates along reads in WGBS, EMS experiments
//   + Or just any variant really

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdbool.h>
#include <stdlib.h>
#include <stdint.h>
#include <getopt.h>
#include <locale.h>
#include <time.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include <pthread.h>
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/kstring.h"
#include "htslib/kseq.h"
#include "htslib/thread_pool.h"
#include "bedidx.h"
#include "quaqc.h"
#include "bam.h"
#include "output.h"
#include "hash.h"
#include "zlib.h"

KSTREAM_INIT(gzFile, gzread, 8192)

// Thread stuff ----------------------------------------------------------------------

static int                sample_count        = 0;
static int                sample_success      = 0;
static int                next_sample_idx     = 0;
static pthread_t         *threads;
static pthread_mutex_t    json_lock           = PTHREAD_MUTEX_INITIALIZER;
static char             **summary_rows        = NULL;  // --summary, by input index
static pthread_mutex_t    sample_success_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t    queue_lock          = PTHREAD_MUTEX_INITIALIZER;

// Command line arguments ------------------------------------------------------------

enum opts_enum {
  MITOCHONDRIA  = 'm',
  PLASTIDS      = 'p',
  TARGET_NAMES  = 'n',
  TARGET_LIST   = 't',
  BLACKLIST     = 'b',
  USE_SECONDARY = '2',
  MAPQ          = 'q',
  OUTPUT_DIR    = 'o',
  FAST          = 'f',
  HELP          = 'h',
  CONTINUE      = 'c',
  VERBOSE       = 'v',
  KEEP_FILTERED = 'S',
  KEEP_DIR      = 'k',
  KEEP_EXT      = 'K',
  THREADS       = 'j',
  JSON          = 'J',
  NO_OUTPUT     = '0',
  PEAKS         = 'P',
  TSS           = 'T',
  USE_NOMATE    = 'N',
  USE_DUPS      = 'd',
  OUTPUT_EXT    = 'O',
  BEDGRAPH      = 'B',
  USE_ALL       = 'A',
  USE_DOVETAILS = 'D',
  LOW_MEM       = 'L',
  TITLE         = 'i',
  RG_NAMES      = 'r',
  RG_LIST       = 'R',
  VERSION       = 'V',
  BED           = 'e',
  QUANT         = 'Q',

  MIN_QLEN      = 1000,
  MIN_FLEN,
  MAX_QLEN,
  MAX_FLEN,
  MAX_DEPTH,
  MAX_QHIST,
  MAX_FHIST,
  RG_TAG,
  USE_CHIMERIC,
  OMIT_GC,
  OMIT_DEPTH,
  TSS_SIZE,
  TSS_QLEN,
  TN5_SHIFT,
  LENIENT,
  STRICT,
  NFR,
  NBR,
  NO_SE,
  FOOTPRINT,
  CHIP,
  BEDGRAPH_TN5,
  BEDGRAPH_QLEN,
  BEDGRAPH_DIR,
  BEDGRAPH_EXT,
  BED_INS,
  BED_TN5,
  BED_DIR,
  BED_EXT,
  QUANT_INS,
  QUANT_TN5,
  QUANT_PN,
  TN5_FWD,
  TN5_REV,
  CALL_PEAKS,
  PEAKS_EXTSIZE,
  PEAKS_LLOCAL,
  PEAKS_QVAL,
  PEAKS_GSIZE,
  PEAKS_MIN_LEN,
  PEAKS_MAX_GAP,
  PEAKS_SPLIT,
  PEAKS_DIR,
  PEAKS_EXT,
  PEAKS_QSCORE,
  QSCORE_EXT,
  SC,
  SC_TAG,
  SC_MIN_FRAGS,
  SC_DIR,
  SC_EXT,
  FRAGS,
  CHROM_SIZES,
  FRAGS_OUT,
  FRAGS_OUT_DIR,
  FRAGS_OUT_EXT,
  MAPQ_255,
  QUANT_FRAG,
  BG_SCALE,
  BG_RPM,
  BG_RPM_PEAKS,
  BIGWIG,
  BIGWIG_DIR,
  BIGWIG_EXT,
  SUMMARY,
  SC_WHITELIST,
  FRAGS_TN5
};

static const char *opts_short = "m:p:n:t:b:2q:o:Sk:K:j:BfhcvJ:0P:T:NDO:AdLi:r:R:VeQ:";

static struct option opts_long[] = {
  { "mitochondria",  required_argument, 0, MITOCHONDRIA  },
  { "plastids",      required_argument, 0, PLASTIDS      },
  { "peaks",         required_argument, 0, PEAKS         },
  { "tss",           required_argument, 0, TSS           },
  { "target-names",  required_argument, 0, TARGET_NAMES  },
  { "target-list",   required_argument, 0, TARGET_LIST   },
  { "blacklist",     required_argument, 0, BLACKLIST     },
  { "use-secondary", no_argument,       0, USE_SECONDARY },
  { "use-chimeric",  no_argument,       0, USE_CHIMERIC  },
  { "use-nomate",    no_argument,       0, USE_NOMATE    },
  { "use-dups",      no_argument,       0, USE_DUPS      },
  { "mapq",          required_argument, 0, MAPQ          },
  { "min-qlen",      required_argument, 0, MIN_QLEN      },
  { "min-flen",      required_argument, 0, MIN_FLEN      },
  { "max-qlen",      required_argument, 0, MAX_QLEN      },
  { "max-flen",      required_argument, 0, MAX_FLEN      },
  { "max-depth",     required_argument, 0, MAX_DEPTH     },
  { "max-qhist",     required_argument, 0, MAX_QHIST     },
  { "max-fhist",     required_argument, 0, MAX_FHIST     },
  { "rg-names",      required_argument, 0, RG_NAMES      },
  { "rg-list",       required_argument, 0, RG_LIST       },
  { "rg-tag",        required_argument, 0, RG_TAG        },
  { "tss-size",      required_argument, 0, TSS_SIZE      },
  { "tss-qlen",      required_argument, 0, TSS_QLEN      },
  { "tss-tn5",       no_argument,       0, TN5_SHIFT     },
  { "use-all",       no_argument,       0, USE_ALL       },
  { "lenient",       no_argument,       0, LENIENT       },
  { "strict",        no_argument,       0, STRICT        },
  { "nfr",           no_argument,       0, NFR           },
  { "nbr",           no_argument,       0, NBR           },
  { "footprint",     no_argument,       0, FOOTPRINT     },
  { "no-se",         no_argument,       0, NO_SE         },
  { "use-dovetails", no_argument,       0, USE_DOVETAILS },
  { "output-dir",    required_argument, 0, OUTPUT_DIR    },
  { "output-ext",    required_argument, 0, OUTPUT_EXT    },
  { "no-output",     no_argument,       0, NO_OUTPUT     },
  { "json",          required_argument, 0, JSON          },
  { "keep",          no_argument,       0, KEEP_FILTERED },
  { "keep-dir",      required_argument, 0, KEEP_DIR      },
  { "keep-ext",      required_argument, 0, KEEP_EXT      },
  { "bedGraph",      no_argument,       0, BEDGRAPH      },
  { "bedGraph-qlen", required_argument, 0, BEDGRAPH_QLEN },
  { "bedGraph-tn5",  no_argument,       0, BEDGRAPH_TN5  },
  { "bedGraph-dir",  required_argument, 0, BEDGRAPH_DIR  },
  { "bedGraph-ext",  required_argument, 0, BEDGRAPH_EXT  },
  { "bed",           no_argument,       0, BED           },
  { "bed-ins",       no_argument,       0, BED_INS       },
  { "bed-tn5",       no_argument,       0, BED_TN5       },
  { "bed-dir",       required_argument, 0, BED_DIR       },
  { "bed-ext",       required_argument, 0, BED_EXT       },
  { "quant",         required_argument, 0, QUANT         },
  { "quant-ins",     no_argument,       0, QUANT_INS     },
  { "quant-tn5",     no_argument,       0, QUANT_TN5     },
  { "quant-pn",      no_argument,       0, QUANT_PN      },
  { "call-peaks",    no_argument,       0, CALL_PEAKS    },
  { "peaks-extsize", required_argument, 0, PEAKS_EXTSIZE },
  { "peaks-llocal",  required_argument, 0, PEAKS_LLOCAL  },
  { "peaks-qval",    required_argument, 0, PEAKS_QVAL    },
  { "peaks-gsize",   required_argument, 0, PEAKS_GSIZE   },
  { "peaks-min-len", required_argument, 0, PEAKS_MIN_LEN },
  { "peaks-max-gap", required_argument, 0, PEAKS_MAX_GAP },
  { "peaks-split",   required_argument, 0, PEAKS_SPLIT   },
  { "peaks-dir",     required_argument, 0, PEAKS_DIR     },
  { "peaks-ext",     required_argument, 0, PEAKS_EXT     },
  { "peaks-qscore",  no_argument,       0, PEAKS_QSCORE  },
  { "qscore-ext",    required_argument, 0, QSCORE_EXT    },
  { "sc",            no_argument,       0, SC            },
  { "sc-tag",        required_argument, 0, SC_TAG        },
  { "sc-min-frags",  required_argument, 0, SC_MIN_FRAGS  },
  { "sc-dir",        required_argument, 0, SC_DIR        },
  { "sc-ext",        required_argument, 0, SC_EXT        },
  { "frags",         no_argument,       0, FRAGS         },
  { "chrom-sizes",   required_argument, 0, CHROM_SIZES   },
  { "frags-out",     no_argument,       0, FRAGS_OUT     },
  { "frags-tn5",     required_argument, 0, FRAGS_TN5     },
  { "frags-out-dir", required_argument, 0, FRAGS_OUT_DIR },
  { "frags-out-ext", required_argument, 0, FRAGS_OUT_EXT },
  { "mapq-255",      no_argument,       0, MAPQ_255      },
  { "quant-frag",    no_argument,       0, QUANT_FRAG    },
  { "bedGraph-scale", required_argument, 0, BG_SCALE     },
  { "bedGraph-rpm",  no_argument,       0, BG_RPM        },
  { "bedGraph-rpm-peaks", no_argument,  0, BG_RPM_PEAKS  },
  { "bigWig",        no_argument,       0, BIGWIG        },
  { "bigWig-dir",    required_argument, 0, BIGWIG_DIR    },
  { "bigWig-ext",    required_argument, 0, BIGWIG_EXT    },
  { "summary",       required_argument, 0, SUMMARY       },
  { "sc-whitelist",  required_argument, 0, SC_WHITELIST  },
  { "tn5-fwd",       required_argument, 0, TN5_FWD       },
  { "tn5-rev",       required_argument, 0, TN5_REV       },
  { "omit-gc",       no_argument,       0, OMIT_GC       },
  { "omit-depth",    no_argument,       0, OMIT_DEPTH    },
  { "threads",       required_argument, 0, THREADS       },
  { "fast",          no_argument,       0, FAST          },
  { "low-mem",       no_argument,       0, LOW_MEM       },
  { "chip",          no_argument,       0, CHIP          },
  { "help",          no_argument,       0, HELP          },
  { "title",         required_argument, 0, TITLE         },
  { "continue",      no_argument,       0, CONTINUE      },
  { "verbose",       no_argument,       0, VERBOSE       },
  { "version",       no_argument,       0, VERSION       },
  { 0,               0,                 0, 0             }
};

static void help(void) {
  printf(
    "quaqc v%s  Copyright (C) %s  Benjamin Jean-Marie Tremblay\n"
    "\n"
    "Usage:  quaqc [options] file1.bam [file2.bam [...]]\n"
    "\n"
    "*  Recommended way to generate BAMs for quaqc during read alignment:   *\n"
    "*    [bowtie2/etc  ... ]  | samtools fixmate -m -u - - \\               *\n"
    "*    | samtools sort -u - | samtools markdup --write-index - file.bam  *\n"
    "\n"
    "Input options:\n"
    " -m, --mitochondria   STR   Mitochondria references names. [%s]\n"
    " -p, --plastids       STR   Plastid reference names. [%s]\n"
    " -P, --peaks          FILE  Peak coordinates in a BED file for FRIP calculation.\n"
    " -T, --tss            FILE  TSS coordinates in a BED file for TSS pileup.\n"
    "\n"
    "Visible read options:\n"
    " -n, --target-names   STR   Only consider reads on target sequences.\n"
    " -t, --target-list    FILE  Only consider reads overlapping ranges in a BED file.\n"
    " -b, --blacklist      FILE  Only consider reads outside ranges in a BED file.\n"
    " -r, --rg-names       STR   Only consider reads with these read groups (RG).\n"
    " -R, --rg-list        FILE  Only consider reads with read groups (RG) in a file.\n"
    "     --rg-tag         STR   Match reads with -r/-R using another tag, such as CB.\n"
    "\n"
    "Filter options:\n"
    " -2, --use-secondary        Allow secondary alignments.\n"
    " -N, --use-nomate           Allow PE reads when the mate does not align properly.\n"
    " -d, --use-dups             Allow duplicate reads.\n"
    "     --use-chimeric         Allow supplemental/chimeric alignments.\n"
    " -D, --use-dovetails        Allow dovetailing PE reads.\n"
    "     --no-se                Discard SE reads.\n"
    " -q, --mapq           INT   Min read MAPQ score. [%d]\n"
    "     --mapq-255             Treat MAPQ 255 as a score (e.g. unique) rather than missing.\n"
    "     --min-qlen       INT   Min alignment length. [%d]\n"
    "     --min-flen       INT   Min fragment length. [%d]\n"
    "     --max-qlen       INT   Max alignment length. [%d]\n"
    "     --max-flen       INT   Max fragment length. [%d]\n"
    " -A, --use-all              Do not apply any filters to mapped reads.\n"
    "\n"
    "Stat options:\n"
    "     --max-depth      INT   Max base depth for read depth histogram. [%d]\n"
    "     --max-qhist      INT   Max alignment length for histogram. [--max-qlen]\n"
    "     --max-fhist      INT   Max fragment length for histogram. [--max-flen]\n"
    "     --tss-size       INT   Size of the TSS region for pileup. [%d]\n"
    "     --tss-qlen       INT   Resize reads (centered on the 5p end) for pileup. [%d]\n"
    "     --tss-tn5              Shift 5-prime end coordinates +%d/-%d bases for pileup.\n"
    "     --omit-gc              Omit calculation of read GC content.\n"
    "     --omit-depth           Omit calculation of read depths.\n"
    "\n"
    "Presets:\n"
    " -f, --fast                 --omit-gc --omit-depth (~15%% shorter runtime)\n"
    /* " -L, --low-mem              --max-depth=1 --max-qhist=1 --max-fhist=1 --tss-size=1\n" */ // hide for now
    "     --lenient              --use-nomate --use-dups --use-dovetails --mapq=10\n"
    "     --strict               --min-flen=50 --max-flen=150 --mapq=40\n"
    "     --nfr                  --no-se --max-flen=120 --tss-tn5\n"
    "     --nbr                  --no-se --min-flen=150 --max-flen=1000 --tss-qlen=0\n"
    "     --footprint            --tss-qlen=1 --tss-size=501 --tss-tn5\n"
    "     --chip                 --tss-qlen=0 --tss-size=5001 (uses --peaks for pileup)\n"
    "\n"
    "Report options:\n"
    " -o, --output-dir     DIR   Directory to save QC report if not that of input.\n"
    " -O, --output-ext     STR   Filename extension for output files. [%s]\n"
    " -0, --no-output            Suppress creation of output QC reports.\n"
    " -J, --json           FILE  Save combined QC as a JSON file. Use '-' for stdout.\n"
    "     --summary        FILE  Save a table of headline metrics, one row per sample\n"
    "                            (shown by MultiQC if named *_mqc.tsv).\n"
    "\n"
    "BAM options:\n"
    " -S, --keep                 Save passing nuclear reads in a new BAM file.\n"
    " -k, --keep-dir       DIR   Directory to create new BAM in if not that of input.\n"
    " -K, --keep-ext       STR   Extension of new BAM. [%s]\n"
    "\n"
    "BedGraph options:\n"
    " -B, --bedGraph             Output a gzipped read density bedGraph.\n"
    "     --bedGraph-qlen  INT   Resize reads (centered on the 5-prime end). [%d]\n"
    "     --bedGraph-tn5         Shift 5-prime end coordinates +%d/-%d bases.\n"
    "     --bedGraph-dir   DIR   Directory to output bedGraphs if not that of input.\n"
    "     --bedGraph-ext   STR   Filename extension for bedGraphs. [%s]\n"
    "     --bedGraph-scale NUM   Multiply bedGraph values by this factor.\n"
    "     --bedGraph-rpm         Scale bedGraph values to reads per million passing\n"
    "                            nuclear reads.\n"
    "     --bedGraph-rpm-peaks   As --bedGraph-rpm, but per million reads in --peaks.\n"
    "     --bigWig               Also (or instead) output the track as a bigWig.\n"
    "     --bigWig-dir     DIR   Directory to output bigWigs if not that of input.\n"
    "     --bigWig-ext     STR   Filename extension for bigWigs. [%s]\n"
    "\n"
    "BED options:\n"
    " -e, --bed                  Output a gzipped BED6 file of passing reads.\n"
    "     --bed-ins              Print 5-prime insertions in BED3 format instead.\n"
    "     --bed-tn5              Adjust coordinates to account for Tn5 shift (+%d/-%d).\n"
    "     --bed-dir        DIR   Directory to output BED files if not that of input.\n"
    "     --bed-ext        STR   Filename extension for BED files. [%s]\n"
    "\n"
    "Fragments file options:\n"
    "     --frags-out            Output a fragments file of passing read pairs\n"
    "                            (chrom, start, end, barcode, count; Tn5-shifted).\n"
    "     --frags-out-dir  DIR   Directory to output fragments files if not that of input.\n"
    "     --frags-out-ext  STR   Filename extension for fragments files. [%s]\n"
    "\n"
    "Quantification options:\n"
    " -Q, --quant          FILE  Output quantification of reads in non-overlapping peaks.\n"
    "     --quant-ins            Quantify based on 5-prime insertion coordinates.\n"
    "     --quant-tn5            Adjust coordinates to account for Tn5 shift (+%d/-%d).\n"
    "     --quant-pn             Use pretty names instead of full file paths.\n"
    "     --quant-frag           Count fragments (once per pair) instead of reads.\n"
    "\n"
    "Peak calling options:\n"
    "     --call-peaks           Call peaks and write <sample>.narrowPeak.gz.\n"
    "                            Without --peaks, the called peaks also set FRiP.\n"
    "     --peaks-extsize  INT   Tn5 insertion extension window. [%d]\n"
    "     --peaks-llocal   INT   Large local lambda window size. [%d]\n"
    "     --peaks-qval     NUM   q-value (FDR) cutoff. [%g]\n"
    "     --peaks-gsize    NUM   Effective genome size for lambda/FDR.\n"
    "                            [effective nuclear genome size; accepts e.g. 1.2e8]\n"
    "     --peaks-min-len  INT   Minimum peak length. [--peaks-extsize]\n"
    "     --peaks-max-gap  INT   Max gap to merge peaks. [%d]\n"
    "     --peaks-split    FRAC  Split a peak at the valley between two local\n"
    "                            maxima when the valley pileup is <FRAC times\n"
    "                            the lower summit. 0<FRAC<1. Off by default.\n"
    "     --peaks-qscore         Also write a -log10(q) bedGraph track.\n"
    "     --peaks-dir      DIR   Output directory for peak files.\n"
    "     --peaks-ext      STR   Filename extension for narrowPeak. [%s]\n"
    "     --qscore-ext     STR   Filename extension for qscore track. [%s]\n"
    "\n"
    "Single-cell options:\n"
    "     --frags                Inputs are fragments files (e.g. from Cell Ranger).\n"
    "     --chrom-sizes    FILE  Sequence names and lengths for --frags (or a .fai).\n"
    "                            Without it, lengths come from the largest fragment end.\n"
    "     --frags-tn5      F,R   Tn5 shift the fragments were made with, added back\n"
    "                            to fragment sizes (Cell Ranger: 4,5). [0,0]\n"
    "     --sc                   Write a per-barcode QC table.\n"
    "     --sc-tag         STR   Tag holding the cell barcode. [%s]\n"
    "     --sc-min-frags   INT   Min passing nuclear fragments to write a barcode. [%d]\n"
    "     --sc-whitelist   FILE  Only use reads with these barcodes (first column).\n"
    "     --sc-dir         DIR   Directory to output barcode tables if not that of input.\n"
    "     --sc-ext         STR   Filename extension for barcode tables. [%s]\n"
    "\n"
    "Modify the adjustments for the various --***-tn5 options:\n"
    "     --tn5-fwd        INT   Change the global Tn5 shift for forward reads. [%d]\n"
    "     --tn5-rev        INT   Change the global Tn5 shift for reverse reads. [%d]\n"
    "\n"
    "Program options:\n"
    " -j, --threads        INT   Number of threads. Extras beyond one per sample\n"
    "                            are used for BAM/BGZF (de)compression. [%d]\n"
    " -i, --title          STR   Assign a title to run.\n"
    " -c, --continue             Do not stop when a sample triggers a program error.\n"
    " -v, --verbose              Print progress messages during runtime.\n"
    " -V, --version              Print the version and exit.\n"
    " -h, --help                 Print this help message.\n"
    , QUAQC_VERSION, QUAQC_YEAR
    , DEFAULT_MITO, DEFAULT_PLTD
    , DEFAULT_MAPQ, DEFAULT_MIN_QLEN, DEFAULT_MIN_FLEN, DEFAULT_MAX_QLEN, DEFAULT_MAX_FLEN
    , DEFAULT_MAX_DEPTH
    , DEFAULT_TSS_SIZE, DEFAULT_TSS_QLEN, TN5_FORWARD_SHIFT, TN5_REVERSE_SHIFT
    , DEFAULT_OUT_EXT, DEFAULT_BAM_EXT, DEFAULT_BG_QLEN, TN5_FORWARD_SHIFT, TN5_REVERSE_SHIFT, DEFAULT_BG_EXT, DEFAULT_BW_EXT
    , TN5_FORWARD_SHIFT, TN5_REVERSE_SHIFT, DEFAULT_BED_EXT
    , DEFAULT_FRAGS_OUT_EXT
    , TN5_FORWARD_SHIFT, TN5_REVERSE_SHIFT
    , DEFAULT_PEAKS_EXTSIZE, DEFAULT_PEAKS_LLOCAL
    , DEFAULT_PEAKS_QVAL, DEFAULT_PEAKS_MAX_GAP
    , DEFAULT_PEAKS_EXT, DEFAULT_QSCORE_EXT
    , DEFAULT_SC_TAG, DEFAULT_SC_MIN_FRAGS, DEFAULT_SC_EXT
    , TN5_FORWARD_SHIFT, TN5_REVERSE_SHIFT
    , DEFAULT_THREADS
  );
}

// Utilities ------------------------------------------------------------ 

static double parse_dbl(const char *str) {
  errno = 0;
  char *end = NULL;
  double num = strtod(str, &end);
  if (errno == ERANGE || end == str || *end != '\0' || !isfinite(num)) {
    quit("Could not parse '%s' as a finite number.", str);
  }
  return num;
}

// This allows the use of scientific notation, which atoi cannot handle.
static int parse_num(const char *str) {
  double num = parse_dbl(str);
  if (num > (double)INT_MAX || num < (double)INT_MIN) {
    quit("Parameter value '%s' is too large to be parsed as an integer.", str);
  }
  return (int)num;
}

static void check_inputs(char **files, const int n) {
  char **rpaths = alloc(sizeof(char *) * n);
  for (int i = 0; i < n; i++) {
    rpaths[i] = realpath(files[i], NULL);
    if (rpaths[i] == NULL) {
      quit("Failed to open file '%s': %s", files[i], strerror(errno));
    }
  }
  int d;
  void *h = str_hash_init(rpaths, 1, &d);
  for (int i = 1; i < n; i++) {
    if (str_hash_exists(h, rpaths[i])) {
      quit("Found duplicate input: '%s'", rpaths[i]);
    } else {
      str_hash_add(h, rpaths[i]);
    }
  }
  str_hash_destroy(h);
  for (int i = 0; i < n; i++) {
    free(rpaths[i]);
  }
  free(rpaths);
}

static bool check_dir(const char *dir) {
  struct stat statbuf;
  return stat(dir, &statbuf) != 0 ? false : !!S_ISDIR(statbuf.st_mode);
}

void *calloc_or_die(size_t size, const char *func_name) {
#ifdef TRACK_ALLOCS
  static size_t alloc_total = 0;
  if (alloc_total == 0) {
    printf("Function\tTotal\tNow\n");
    printf("------------------------------------------------------------\n");
  }
  alloc_total += size;
  printf("%s\t%f MB\t%zu B\n", func_name, (double)alloc_total / 1024.0 / 1024.0, size);
#endif
  void *result = calloc(1, size);
  if (result == NULL) {
    fprintf(stderr, "[E::%s] Out of memory (requested %lu B).\n",
      func_name, size);
    exit(EXIT_FAILURE);
  }
  return result;
}

long get_mem(void) {
  struct rusage mem;
  getrusage(RUSAGE_SELF, &mem);
  long bytes = mem.ru_maxrss;
#ifdef __linux__
  bytes *= 1024; // ru_maxrss is in KBytes on linux, Bytes on macOS
#endif
  return bytes;
}

static void print_mem(void) {
  long bytes = get_mem();
  fprintf(stderr, "Peak memory usage: %'.2f MB\n",
    ((double) bytes / 1024.0) / 1024.0);
}

void print_time(const time_t s) {
  if (s > 7200) {
    fprintf(stderr, "%'.2f hours.\n", ((double) s / 60.0) / 60.0);
  } else if (s > 120) {
    fprintf(stderr, "%'.2f minutes.\n", (double) s / 60.0);
  } else {
    fprintf(stderr, "%'ld second%s.\n", s, pluralize(s));
  }
}

static int str_split(char *str, char **res, const char sep, const int max_size) {
  const char delim[2] = { sep, '\0' };
  int field_n = 0;
  if (strlen(str) == 0) return 0;
  res[field_n++] = strtok(str, delim);
  while (field_n < max_size && res[field_n - 1] != NULL) {
    res[field_n++] = strtok(NULL, delim);
  }
  if (field_n == max_size && res[field_n - 1] != NULL) return -1;
  return field_n - 1;
}

static void *str_split_and_hash(char *str, int *n, int *dups, const char sep) {
  const char delim[2] = { sep, '\0' };
  *n = 0;
  *dups = 0;
  if (strlen(str) == 0) return NULL;
  int d, d_n = 0;
  char *rg;
  void *h = str_hash_init(NULL, 0, &d);
  rg = strtok(str, delim);
  for (int i = 0; i < MAX_HASH_SIZE && rg != NULL; i++) {
    d = str_hash_add(h, rg);
    d_n += d == 0;
    *n += 1;
    rg = strtok(NULL, delim);   
  }
  *dups = d_n;
  if (rg != NULL) {
    *n = -1;
  } else {
    *n -= *dups;
  }
  return h;
}

// With first_field, only the text before the first tab, comma or space is kept.
static void *read_file_and_hash(const char *fn, int *n, int *dups, const bool first_field) {
  *n = 0;
  *dups = 0;
  int d, d_n = 0;
  void *h = str_hash_init(NULL, 0, &d);
  gzFile fp = gzopen(fn, "r");
  if (fp == 0) {
    *n = -2;
    return NULL;
  }
  kstring_t str = { 0, 0, NULL };
  kstream_t *ks = ks_init(fp);
  int ks_len, dret, l_n = 0;
  while ((ks_len = ks_getuntil(ks, KS_SEP_LINE, &str, &dret)) >= 0) {
    if (first_field) str.s[strcspn(str.s, "\t, \r")] = '\0';
    if (ks_len > 0 && str.s[0] != '\0') {
      l_n++;
      if (l_n > MAX_HASH_SIZE) {
        *n = -1;
        str_hash_free_and_destroy(h);
        return NULL;
      }
      char *key = strdup(str.s);
      d = str_hash_add(h, key);
      if (d == 0) free(key);
      d_n += d == 0;
    }
  }
  ks_destroy(ks);
  free(str.s);
  if (gzclose(fp) != Z_OK) {
    fp = NULL;
    *n = -3;
    str_hash_free_and_destroy(h);
    return NULL;
  }
  *n = l_n;
  if (l_n == 0) {
    str_hash_free_and_destroy(h);
    return NULL;
  } else {
    *dups = d_n;
    *n -= *dups;
    return h;
  }
}

// params_t ----------------------------------------------------------------------

static params_t *params; // quaqc_thread_handler() needs to be able to see this globally

typedef struct { const char *p; int i; } argp_t;

static int cmp_argp(const void *a, const void *b) {
  const uintptr_t x = (uintptr_t) ((const argp_t *) a)->p, y = (uintptr_t) ((const argp_t *) b)->p;
  return x < y ? -1 : x > y;
}

// getopt_long() permutes argv, so put the clone (whose strings it has not
// modified) in the same order. orig holds the argv pointers before parsing.
static void permute_argv_clone(params_t *params, char **orig, char **argv, const int argc) {
  argp_t *idx = alloc(sizeof(argp_t) * argc);
  char **sorted = alloc(sizeof(char *) * (argc + 1));
  for (int i = 0; i < argc; i++) {
    idx[i].p = orig[i];
    idx[i].i = i;
  }
  qsort(idx, argc, sizeof(argp_t), cmp_argp);
  for (int i = 0; i < argc; i++) {
    argp_t key = { argv[i], 0 };
    argp_t *hit = bsearch(&key, idx, argc, sizeof(argp_t), cmp_argp);
    if (hit == NULL) quit("Failed to parse the command line.");
    sorted[i] = params->argv[hit->i];
  }
  free(params->argv);
  params->argv = sorted;
  free(idx);
}

static params_t *init_params(int argc, char **argv) {
  char **argv_clone = alloc((argc + 1) * sizeof(char *));
  for (int i = 0; i < argc; i++) {
    argv_clone[i] = strdup(argv[i]);
  }
  params_t *params  = alloc(sizeof(params_t));
  params->argv      = argv_clone;
  params->argc      = argc;
  params->mapq      = DEFAULT_MAPQ;
  params->qlen_max  = DEFAULT_MAX_QLEN;
  params->flen_max  = DEFAULT_MAX_FLEN;
  params->qlen_min  = DEFAULT_MIN_QLEN;
  params->flen_min  = DEFAULT_MIN_FLEN;
  params->depth_max = DEFAULT_MAX_DEPTH;
  params->tss_size  = DEFAULT_TSS_SIZE;
  params->tss_qlen  = DEFAULT_TSS_QLEN;
  params->bg_qlen   = DEFAULT_BG_QLEN;
  params->rg_tag    = DEFAULT_RG_TAG;
  params->sc_tag    = DEFAULT_SC_TAG;
  params->sc_min_frags = DEFAULT_SC_MIN_FRAGS;
  params->bg_scale = 1.0;
  params->tn5_fwd   = TN5_FORWARD_SHIFT;
  params->tn5_rev   = TN5_REVERSE_SHIFT;
  params->peaks_max_gap = -1;  // -1 = DEFAULT_PEAKS_MAX_GAP.
  params->qerr      = true;
  params->threads   = DEFAULT_THREADS;
  return params;
}

static void destroy_params(params_t *params) {
  for (int i = 0; i < params->argc + 1; i++) {
    free(params->argv[i]);
  }
  free(params->argv);
  bed_destroy(params->peaks);
  bed_destroy(params->tss);
  bed_destroy(params->sc_tss);
  bed_destroy(params->blist);
  bed_destroy(params->tlist);
  str_hash_destroy(params->mito);           // v
  str_hash_destroy(params->pltd);           // -> Keys owned by argv
  str_hash_destroy(params->tseqs);          // ^
  str_hash_free_and_destroy(params->sc_wl);
  if (params->trg_owned) {
    str_hash_free_and_destroy(params->trg);
  } else {
    str_hash_destroy(params->trg);
  }
  free(params);
}

// quant_t ----------------------------------------------------------------------

static quant_t *quant = NULL;

static quant_t *init_quant(const int64_t nfiles) {
  quant_t *quant = alloc(sizeof(quant_t));
  quant->file_n = nfiles;
  quant->file_names = alloc(sizeof(char *) * nfiles);
  quant->counts = alloc(sizeof(int64_t *) * nfiles);
  quant->peak_m = DEFAULT_QUANT_INIT_ALLOC;
  quant->peak_names = alloc(sizeof(char *) * quant->peak_m);
  return quant;
}

void realloc_quant_names(quant_t *quant) {
  quant->peak_m *= 2;
  char **tmp_peak_names = realloc(quant->peak_names, quant->peak_m * sizeof(char *));
  if (tmp_peak_names == NULL) {
    quit("[E::realloc_quant_names] Out of memory (requested %llu B).\n", quant->peak_m * sizeof(char *));
  }
  quant->peak_names = tmp_peak_names;
}

void alloc_quant_counts(quant_t *quant) {
  for (int64_t i = 0; i < quant->file_n; i++) {
    quant->counts[i] = alloc(sizeof(int64_t) * quant->peak_n);
  }
}

static void destroy_quant(quant_t *quant) {
  if (quant != NULL) {
    for (int64_t i = 0; i < quant->peak_n; i++) {
      free(quant->peak_names[i]);
    }
    for (int64_t i = 0; i < quant->file_n; i++) {
      free(quant->counts[i]);
      free(quant->file_names[i]);
    }
    free(quant->peak_names);
    free(quant->counts);
    free(quant->file_names);
  }
  free(quant);
}

// globals_t ----------------------------------------------------------------------

static globals_t *init_globals(const params_t *params) {
  globals_t *globals = alloc(sizeof(globals_t));
  check_for_large_i32(params->qhist_max, "--max-qhist");
  globals->read_sizes = alloc(sizeof(int32_t) * (params->qhist_max + 1));
  check_for_large_i32(params->fhist_max, "--max-fhist");
  globals->frag_sizes = alloc(sizeof(int32_t) * (params->fhist_max + 1));
  check_for_large_i32(params->tss_size, "--tss-size");
  globals->tss = alloc(sizeof(int32_t) * params->tss_size);
  check_for_large_i32(params->depth_max, "--max-depth");
  globals->depths = alloc(sizeof(int64_t) * (params->depth_max + 1));
  return globals;
}

static void reset_globals(globals_t *globals, const params_t *params) {
  memset(globals->mapqs, 0, sizeof(int32_t) * 256);
  memset(globals->read_gc, 0, sizeof(int32_t) * 101);
  memset(globals->read_sizes, 0, sizeof(int32_t) * (params->qhist_max + 1));
  memset(globals->frag_sizes, 0, sizeof(int32_t) * (params->fhist_max + 1));
  memset(globals->tss, 0, sizeof(int32_t) * params->tss_size);
  memset(globals->depths, 0, sizeof(int64_t) * (params->depth_max + 1));
  globals->cx_total = globals->cx_distinct = globals->cx_m1 = globals->cx_m2 = 0;
}

static void free_seq_names(results_t *results) {
  if (results->seq_names == NULL) return;
  for (int64_t i = 0; i < results->seq_n; i++) free(results->seq_names[i]);
  free(results->seq_names);
  results->seq_names = NULL;
}

static void destroy_globals(globals_t *globals) {
  free(globals->depths);
  free(globals->read_sizes);
  free(globals->frag_sizes);
  free(globals->tss);
  free(globals);
}

// results_t ----------------------------------------------------------------------

static results_t **results;  // quaqc_thread_handler() needs to be able to see this globally

static results_t *init_results(const params_t *params) {
  results_t *results = alloc(sizeof(results_t));
  results->nucl_shared = init_globals(params);
  return results;
}

static void reset_results(results_t *results, const params_t *params) {
  free_seq_names(results);
  free(results->sc_fn);
  stats_t *tmp;
  while (results->seqs != NULL) {
    tmp = results->seqs;
    results->seqs = results->seqs->next;
    free(tmp);
  }
  free(results->nucl);
  free(results->pltd);
  free(results->mito);
  globals_t *globals = results->nucl_shared;
  reset_globals(globals, params);
  memset(results, 0, sizeof(results_t));
  results->nucl_shared = globals;
}

static void destroy_results(results_t *results) {
  if (results == NULL) return;
  free_seq_names(results);
  free(results->sc_fn);
  stats_t *tmp;
  while (results->seqs != NULL) {
    tmp = results->seqs;
    results->seqs = results->seqs->next;
    free(tmp);
  }
  destroy_globals(results->nucl_shared);
  free(results->nucl);
  free(results->pltd);
  free(results->mito);
  free(results);
}

// main program loop ----------------------------------------------------------------------

// Pop the next sample index from the shared queue; false once drained.
static bool pop_next_sample(int *out) {
  pthread_mutex_lock(&queue_lock);
  int i = next_sample_idx;
  if (i < sample_count) next_sample_idx = i + 1;
  pthread_mutex_unlock(&queue_lock);
  if (i >= sample_count) return false;
  *out = i;
  return true;
}

static void *quaqc_thread_handler(void *tind_ptr) {
  const int my_tid = *((int *) tind_ptr);
  int i;
  while (pop_next_sample(&i)) {
    char *sample = params->argv[i + optind];
    htsFile *bam = NULL;

    msg("Starting file: %s [thread#%d]\n", sample, my_tid + 1);
    if (params->frags) goto run;

    bam = hts_open(sample, "r");
    if (bam == NULL) {
      error(params->qerr, "Failed to open file '%s'.", sample);
      goto loop_end;
    }

    bam->idx = sam_index_load(bam, sample);
    if (bam->idx == NULL) {
      msg("Building missing index ...");
      if (sam_index_build(sample, 0) < 0) {
        error(params->qerr, "Failed to build index for file '%s'.", sample);
        warn("Giving up on file '%s'.", sample);
        goto loop_end;
      }
      bam->idx = sam_index_load(bam, sample);
      msg("done.\n");
    }

    if (params->tpool.pool != NULL) {
      htsThreadPool tp = params->tpool;
      if (hts_set_thread_pool(bam, &tp) < 0) {
        warn("Failed to attach thread pool to '%s', reading it single-threaded.", sample);
      }
    }

    if (!bam) {
      error(params->qerr, "Bad input for file '%s'.", sample);
      warn("Giving up on file '%s'.", sample);
      goto loop_end;
    }

run:
    quaqc_run(sample, bam, results[my_tid], params, quant, i);

    if (!results[my_tid]->success) {
      error(params->qerr, "Failed to run QC on file '%s'.", sample);
      goto loop_end;
    }

    if (!params->no_out && print_results(sample, results[my_tid], params)) {
      error(params->qerr, "Failed to output QC results on file '%s'.", sample);
      goto loop_end;
    }

    pthread_mutex_lock(&sample_success_lock);
    sample_success++;
    pthread_mutex_unlock(&sample_success_lock);

loop_end:

    if (summary_rows != NULL) {
      summary_rows[i] = summary_row(sample, results[my_tid]->success ? results[my_tid] : NULL, params);
    }

    if (params->json != NULL) {
      pthread_mutex_lock(&json_lock);
      if (results[my_tid]->success) {
        if (append_json_result(sample, results[my_tid], params)) {
          error(params->qerr, "Failed to write to JSON for sample '%s'", sample);
          // TODO: Should I give up on creating the JSON and set params->json = NULL? Or quit even if -c is set?
        }
      } else {
        if (append_json_fail(sample)) {
          error(params->qerr, "Failed to write to JSON for sample '%s'", sample);
        }
      }
      pthread_mutex_unlock(&json_lock);
    }

    reset_results(results[my_tid], params);
    if (bam != NULL) hts_close(bam);

  } // END: while (pop_next_sample(&i))
  return NULL;
}

// Program entry ----------------------------------------------------------------------

static int quaqc_main(int argc, char *argv[]) {

  /* fprintf(stderr, "%zu\n", sizeof(stats_t)); */

  setlocale(LC_NUMERIC, "en_US.UTF-8");  // For thousandths sep

  char default_pltd[sizeof(DEFAULT_PLTD)] = DEFAULT_PLTD;
  char default_mito[sizeof(DEFAULT_MITO)] = DEFAULT_MITO;
  char *pltd[1024], *mito[1024];
  int pltd_n = -1, mito_n = -1, tseqs_n, trg_n;
  params = init_params(argc, argv);
  char *peak_bed = NULL;
  char **argv_orig = alloc(sizeof(char *) * argc);
  memcpy(argv_orig, argv, sizeof(char *) * argc);

  int opt, mapq_tmp, d;
  while ((opt = getopt_long(argc, argv, opts_short, opts_long, NULL)) != -1) {
    switch (opt) {
      case MITOCHONDRIA:
        if (params->mito != NULL) {
          quit("--mitochondria has already been set.");
        }
        params->mito = str_split_and_hash(optarg, &mito_n, &d, ',');
        if (mito_n == 0) {
          quit("Failed to parse any mitochondria (--mitochondria).");
        } else if (mito_n == -1) {
          quit("Too many mitochondria specified, max = %'d (--mitochondria).", MAX_HASH_SIZE);
        }
        if (d > 0) warn("Found duplicate names in --mitochondria.");
        break;
      case PLASTIDS:
        if (params->pltd != NULL) {
          quit("--plastids has already been set.");
        }
        params->pltd = str_split_and_hash(optarg, &pltd_n, &d, ',');
        if (pltd_n == 0) {
          quit("Failed to parse any plastids (--plastids).");
        } else if (pltd_n == -1) {
          quit("Too many plastids specified, max = %'d (--plastids).", MAX_HASH_SIZE);
        }
        if (d > 0) warn("Found duplicate names in --plastids.");
        break;
      case PEAKS:
        if (peak_bed != NULL) {
          quit("--peaks has already been set.");
        }
        peak_bed = optarg;
        break;
      case TSS:
        if (params->tss != NULL) {
          quit("--tss has already been set.");
        }
        params->tss = bed_read(optarg, NULL);
        if (params->tss == NULL) {
          quit("Failed to read --tss.");
        }
        params->tss_fn = optarg;
        params->tss_n = bed_n(params->tss);
        break;
      case TARGET_NAMES:
        if (params->tseqs != NULL) {
          quit("--target-names has already been set.");
        }
        params->tseqs = str_split_and_hash(optarg, &tseqs_n, &d, ',');
        if (tseqs_n == 0) {
          quit("Failed to parse any target names (--target-names).");
        } else if (tseqs_n == -1) {
          quit("Too many target names specified, max = %'d (--target-names).", MAX_HASH_SIZE);
        }
        if (d > 0) warn("Found duplicate names in --target-names.");
        break;
      case TARGET_LIST:
        if (params->tlist != NULL) {
          quit("--target-list has already been set.");
        }
        params->tlist = bed_read(optarg, NULL);
        if (params->tlist == NULL) {
          quit("Failed to read --target-list.");
        }
        bed_unify(params->tlist);
        params->tlist_n = bed_n(params->tlist);
        break;
      case BLACKLIST:
        if (params->blist != NULL) {
          quit("--blacklist has already been set.");
        }
        params->blist = bed_read(optarg, NULL);
        if (params->blist == NULL) {
          quit("Failed to read --blacklist.");
        }
        bed_unify(params->blist);
        params->blist_n = bed_n(params->blist);
        break;
      case RG_NAMES:
        if (params->trg != NULL) {
          quit("Target read groups have already been set (--rg-names).");
        }
        params->trg = str_split_and_hash(optarg, &trg_n, &d, ',');
        if (trg_n == 0) {
          quit("Failed to parse any read groups (--rg-names).");
        } else if (trg_n == -1) {
          quit("Too many read groups specified, max = %'d (--rg-names).", MAX_HASH_SIZE);
        } else {
          params->trg_n = trg_n;
        }
        if (d > 0) warn("Found duplicate names in --rg-names.");
        break;
      case RG_LIST:
        if (params->trg != NULL) {
          quit("Target read groups have already been set (--rg-list).");
        }
        params->trg = read_file_and_hash(optarg, &trg_n, &d, false);
        params->trg_owned = true;
        if (trg_n == 0) {
          quit("Failed to parse any read groups (--rg-list).");
        } else if (trg_n == -1) {
          quit("Too many read groups specified, max = %'d (--rg-list).", MAX_HASH_SIZE);
        } else if (trg_n == -2) {
          quit("Failed to open file (--rg-list).");
        } else if (trg_n == -3) {
          warn("Failed to close file (--rg-list).");
        }
        if (d > 0) warn("Found duplicate names in --rg-list.");
        break;
      case RG_TAG:
        if (strcmp(params->rg_tag, optarg) == 0) {
          quit("Read group tag has already been set (--rg-tag)");
        }
        params->rg_tag = optarg;
        break;
      case USE_SECONDARY:
        if (params->use_2nd) {
          quit("--use-secondary has already been set.");
        }
        params->use_2nd = true;
        break;
      case USE_CHIMERIC:
        if (params->use_chi) {
          quit("--use-chimeric has already been set.");
        }
        params->use_chi = true;
        break;
      case USE_NOMATE:
        if (params->use_nomate) {
          quit("--use-nomate has already been set.");
        }
        params->use_nomate = true;
        break;
      case USE_DUPS:
        if (params->use_dups) {
          quit("--use-dups has already been set.");
        }
        params->use_dups = true;
        break;
      case MAPQ:
        if (params->mapq != DEFAULT_MAPQ) {
          quit("--mapq has already been set.");
        }
        mapq_tmp = parse_num(optarg);
        if (mapq_tmp < 0 || mapq_tmp > 255) {
          quit("--mapq must be in the range 0-255.");
        }
        params->mapq = (uint8_t) mapq_tmp;
        break;
      case MIN_QLEN:
        if (params->qlen_min != DEFAULT_MIN_QLEN) {
          quit("--min-qlen has already been set.");
        }
        params->qlen_min = parse_num(optarg);
        if (params->qlen_min < 0) {
          quit("--min-qlen cannot be <0.");
        }
        break;
      case MIN_FLEN:
        if (params->flen_min != DEFAULT_MIN_FLEN) {
          quit("--min-flen has already been set.");
        }
        params->flen_min = parse_num(optarg);
        if (params->flen_min < 0) {
          quit("--min-flen cannot be <0.");
        }
        break;
      case MAX_QLEN:
        if (params->qlen_max != DEFAULT_MAX_QLEN) {
          quit("--max-qlen has already been set.");
        }
        params->qlen_max = parse_num(optarg);
        if (params->qlen_max < 1) {
          quit("--max-qlen cannot be <1.");
        }
        break;
      case MAX_FLEN:
        if (params->flen_max != DEFAULT_MAX_FLEN) {
          quit("--max-flen has already been set.");
        }
        params->flen_max = parse_num(optarg);
        if (params->flen_max < 1) {
          quit("--max-flen cannot be <1.");
        }
        break;
      case MAX_DEPTH:
        if (params->depth_max != DEFAULT_MAX_DEPTH) {
          quit("--max-depth has already been set.");
        }
        params->depth_max = parse_num(optarg);
        if (params->depth_max < 1) {
          quit("--max-depth cannot be <1.");
        }
        break;
      case MAX_QHIST:
        if (params->qhist_max != 0) {
          quit("--max-qhist has already been set.");
        }
        params->qhist_max = parse_num(optarg);
        if (params->qhist_max < 1) {
          quit("--max-qhist cannot be <1.");
        }
        break;
      case MAX_FHIST:
        if (params->fhist_max != 0) {
          quit("--max-fhist has already been set.");
        }
        params->fhist_max = parse_num(optarg);
        if (params->fhist_max < 1) {
          quit("--max-fhist cannot be <1.");
        }
        break;
      case TSS_SIZE:
        if (params->tss_size != DEFAULT_TSS_SIZE) {
          quit("--tss-size has already been set.");
        }
        params->tss_size = parse_num(optarg);
        if (params->tss_size < 1) {
          quit("--tss-size cannot be <1.");
        }
        break;
      case TSS_QLEN:
        if (params->tss_qlen != DEFAULT_TSS_QLEN) {
          quit("--tss-qlen has already been set.");
        }
        params->tss_qlen = parse_num(optarg);
        if (params->tss_qlen < 0) {
          quit("--tss-qlen cannot be a negative value.");
        }
        break;
      case TN5_SHIFT:
        if (params->tn5_shift) {
          quit("--tss-tn5 has already been set.");
        }
        params->tn5_shift = true;
        break;
      case USE_ALL:
        if (params->use_all) {
          quit("--use-all has already been set.");
        }
        params->use_all = true;
        break;
      case LENIENT:
        if (params->lenient) {
          quit("--lenient has already been set.");
        }
        params->lenient = true;
        break;
      case STRICT:
        if (params->strict) {
          quit("--strict has already been set.");
        }
        params->strict = true;
        break;
      case NFR:
        if (params->nfr) {
          quit("--nfr has already been set.");
        }
        params->nfr = true;
        break;
      case NBR:
        if (params->nbr) {
          quit("--nbr has already been set.");
        }
        params->nbr = true;
        break;
      case LOW_MEM:
        if (params->low_mem) {
          quit("--low-mem has already been set.");
        }
        params->low_mem = true;
        break;
      case FOOTPRINT:
        if (params->footprint) {
          quit("--footprint has already been set.");
        }
        params->footprint = true;
        break;
      case CHIP:
        if (params->chip) {
          quit("--chip has already been set.");
        }
        params->chip = true;
        break;
      case NO_SE:
        if (params->no_se) {
          quit("--no-se has already been set.");
        }
        params->no_se = true;
        break;
      case USE_DOVETAILS:
        if (params->use_dovetail) {
          quit("--use-dovetail has already been set.");
        }
        params->use_dovetail = true;
        break;
      case OUTPUT_DIR:
        if (params->out_dir != NULL) {
          quit("--output-dir has already been set.");
        }
        params->out_dir = optarg;
        if (!check_dir(params->out_dir)) {
          quit("Incorrect directory provided to --output-dir.");
        }
        break;
      case OUTPUT_EXT:
        if (params->out_ext != NULL) {
          quit("--output-ext has already been set.");
        }
        params->out_ext = optarg;
        if (strlen(params->out_ext) < 1) {
          quit("--output-ext cannot be an empty string.");
        }
        break;
      case NO_OUTPUT:
        if (params->no_out) {
          quit("--no-output has already been set.");
        }
        params->no_out = true;
        break;
      case KEEP_FILTERED:
        if (params->save) {
          quit("--keep-filtered has already been set.");
        }
        params->save = true;
        break;
      case KEEP_DIR:
        if (params->keep_dir != NULL) {
          quit("--keep-dir has already been set.");
        }
        params->keep_dir = optarg;
        if (!check_dir(params->keep_dir)) {
          quit("Incorrect directory provided to --keep-dir.");
        }
        break;
      case KEEP_EXT:
        if (params->keep_ext != NULL) {
          quit("--keep-ext has already been set.");
        }
        params->keep_ext = optarg;
        if (strlen(params->keep_ext) < 1) {
          quit("--keep-ext cannot be an empty string.");
        }
        break;
      case JSON:
        if (params->json != NULL) {
          quit("--json has already been set.");
        }
        params->json = optarg;
        if (strlen(params->json) < 1) {
          quit("--json cannot be an empty string.");
        }
        break;
      case BEDGRAPH:
        if (params->bedGraph) {
          quit("--bedGraph has already been set.");
        }
        params->bedGraph = true;
        break;
      case BEDGRAPH_TN5:
        if (params->bg_tn5) {
          quit("--bedGraph-tn5 has already been set.");
        }
        params->bg_tn5 = true;
        break;
      case BEDGRAPH_QLEN:
        if (params->bg_qlen != DEFAULT_BG_QLEN) {
          quit("--bedGraph-qlen has already been set.");
        }
        params->bg_qlen = parse_num(optarg);
        if (params->bg_qlen < 0) {
          quit("--bedGraph-qlen cannot be a negative value.");
        }
        break;
      case BEDGRAPH_DIR:
        if (params->bg_dir != NULL) {
          quit("--bedGraph-dir has already been set.");
        }
        params->bg_dir = optarg;
        if (!check_dir(params->bg_dir)) {
          quit("Incorrect directory provided to --bedGraph-dir.");
        }
        break;
      case BEDGRAPH_EXT:
        if (params->bg_ext != NULL) {
          quit("--bedGraph-ext has already been set.");
        }
        params->bg_ext = optarg;
        if (strlen(params->bg_ext) < 1) {
          quit("--bedGraph-ext cannot be an empty string.");
        }
        break;
      case BED:
        if (params->bed) {
          quit("--bed has already been set.");
        }
        params->bed = true;
        break;
      case BED_INS:
        if (params->bed_ins) {
          quit("--bed-ins has already been set.");
        }
        params->bed_ins = true;
        break;
      case BED_TN5:
        if (params->bed_tn5) {
          quit("--bed-tn5 has already been set.");
        }
        params->bed_tn5 = true;
        break;
      case FRAGS:
        params->frags = true;
        break;
      case FRAGS_OUT:
        params->frags_out = true;
        break;
      case FRAGS_TN5: {
        char *e1, *e2 = NULL;
        errno = 0;
        long fwd = strtol(optarg, &e1, 10), rev = -1;
        if (e1 != optarg && *e1 == ',') rev = strtol(e1 + 1, &e2, 10);
        if (errno || e2 == NULL || e2 == e1 + 1 || *e2 != '\0' ||
            fwd < 0 || rev < 0 || fwd > MAX_FRAGS_TN5 || rev > MAX_FRAGS_TN5) {
          quit("--frags-tn5 must be two integers from 0 to %d, e.g. 4,5.", MAX_FRAGS_TN5);
        }
        params->frags_tn5_fwd = (int) fwd;
        params->frags_tn5_rev = (int) rev;
        break;
      }
      case FRAGS_OUT_DIR:
        params->frags_out_dir = optarg;
        if (!check_dir(params->frags_out_dir)) {
          quit("Incorrect directory provided to --frags-out-dir.");
        }
        break;
      case FRAGS_OUT_EXT:
        params->frags_out_ext = optarg;
        if (strlen(optarg) < 1) quit("--frags-out-ext cannot be an empty string.");
        break;
      case MAPQ_255:
        params->mapq255 = true;
        break;
      case QUANT_FRAG:
        params->quant_frag = true;
        break;
      case BG_SCALE:
        params->bg_scale = parse_dbl(optarg);
        if (!(params->bg_scale > 0.0)) quit("--bedGraph-scale must be a positive number.");
        break;
      case BG_RPM:
        params->bg_rpm = true;
        break;
      case BG_RPM_PEAKS:
        params->bg_rpm_peaks = true;
        break;
      case BIGWIG:
        if (params->bigwig) {
          quit("--bigWig has already been set.");
        }
        params->bigwig = true;
        break;
      case BIGWIG_DIR:
        if (params->bw_dir != NULL) {
          quit("--bigWig-dir has already been set.");
        }
        params->bw_dir = optarg;
        if (!check_dir(params->bw_dir)) {
          quit("Incorrect directory provided to --bigWig-dir.");
        }
        break;
      case BIGWIG_EXT:
        if (params->bw_ext != NULL) {
          quit("--bigWig-ext has already been set.");
        }
        params->bw_ext = optarg;
        if (strlen(params->bw_ext) < 1) {
          quit("--bigWig-ext cannot be an empty string.");
        }
        break;
      case SC_WHITELIST: {
        if (params->sc_wl != NULL) {
          quit("--sc-whitelist has already been set.");
        }
        int wl_n, d;
        params->sc_wl = read_file_and_hash(optarg, &wl_n, &d, true);
        params->sc_wl_fn = optarg;
        if (wl_n == 0) {
          quit("Failed to parse any barcodes (--sc-whitelist).");
        } else if (wl_n == -1) {
          quit("Too many barcodes specified, max = %'d (--sc-whitelist).", MAX_HASH_SIZE);
        } else if (wl_n == -2) {
          quit("Failed to open file (--sc-whitelist).");
        } else if (wl_n == -3) {
          warn("Failed to close file (--sc-whitelist).");
        }
        if (d > 0) warn("Found duplicate barcodes in --sc-whitelist.");
        break;
      }
      case CHROM_SIZES:
        if (params->chrom_sizes != NULL) {
          quit("--chrom-sizes has already been set.");
        }
        params->chrom_sizes = optarg;
        break;
      case SC:
        if (params->sc) {
          quit("--sc has already been set.");
        }
        params->sc = true;
        break;
      case SC_TAG:
        if (strlen(optarg) != 2) {
          quit("--sc-tag must be a two-character SAM tag.");
        }
        params->sc_tag = optarg;
        break;
      case SC_MIN_FRAGS:
        params->sc_min_frags = parse_num(optarg);
        if (params->sc_min_frags < 0) {
          quit("--sc-min-frags must be zero or a positive integer.");
        }
        break;
      case SC_DIR:
        if (params->sc_dir != NULL) {
          quit("--sc-dir has already been set.");
        }
        params->sc_dir = optarg;
        if (!check_dir(params->sc_dir)) {
          quit("Incorrect directory provided to --sc-dir.");
        }
        break;
      case SC_EXT:
        if (params->sc_ext != NULL) {
          quit("--sc-ext has already been set.");
        }
        params->sc_ext = optarg;
        if (strlen(params->sc_ext) < 1) {
          quit("--sc-ext cannot be an empty string.");
        }
        break;
      case BED_DIR:
        if (params->bed_dir != NULL) {
          quit("--bed-dir has already been set.");
        }
        params->bed_dir = optarg;
        if (!check_dir(params->bed_dir)) {
          quit("Incorrect directory provided to --bed-dir.");
        }
        break;
      case BED_EXT:
        if (params->bed_ext != NULL) {
          quit("--bed-ext has already been set.");
        }
        params->bed_ext = optarg;
        if (strlen(params->bed_ext) < 1) {
          quit("--bed-ext cannot be an empty string.");
        }
        break;
      case QUANT:
        if (params->quant_f != NULL) {
          quit("--quant has already been set.");
        }
        params->quant_f = optarg;
        if (strlen(params->quant_f) < 1) {
          quit("--quant cannot be an empty string.");
        }
        break;
      case SUMMARY:
        if (params->summary_f != NULL) {
          quit("--summary has already been set.");
        }
        params->summary_f = optarg;
        if (strlen(params->summary_f) < 1) {
          quit("--summary cannot be an empty string.");
        }
        break;
      case QUANT_INS:
        if (params->quant_ins) {
          quit("--quant-ins has already been set.");
        }
        params->quant_ins = true;
        break;
      case QUANT_TN5:
        if (params->quant_tn5) {
          quit("--quant-tn5 has already been set.");
        }
        params->quant_tn5 = true;
        break;
      case QUANT_PN:
        if (params->quant_pn) {
          quit("--quant-pn has already been set.");
        }
        params->quant_pn = true;
        break;
      case CALL_PEAKS:
        if (params->call_peaks) {
          quit("--call-peaks has already been set.");
        }
        params->call_peaks = true;
        break;
      case PEAKS_EXTSIZE:
        if (params->peaks_extsize != 0) {
          quit("--peaks-extsize has already been set.");
        }
        params->peaks_extsize = parse_num(optarg);
        if (params->peaks_extsize < 1) {
          quit("--peaks-extsize must be a positive integer.");
        }
        break;
      case PEAKS_LLOCAL:
        if (params->peaks_llocal != 0) {
          quit("--peaks-llocal has already been set.");
        }
        params->peaks_llocal = parse_num(optarg);
        if (params->peaks_llocal < 1) {
          quit("--peaks-llocal must be a positive integer.");
        }
        break;
      case PEAKS_QVAL:
        if (params->peaks_qval != 0.0) {
          quit("--peaks-qval has already been set.");
        }
        params->peaks_qval = parse_dbl(optarg);
        if (params->peaks_qval <= 0.0 || params->peaks_qval >= 1.0) {
          quit("--peaks-qval must be between 0 and 1 (exclusive).");
        }
        break;
      case PEAKS_GSIZE: {
        if (params->peaks_gsize != 0) {
          quit("--peaks-gsize has already been set.");
        }
        double gs = parse_dbl(optarg);   // accepts e.g. 1.2e8
        if (gs < 1.0 || gs >= 0x1p63) {
          quit("--peaks-gsize must be a positive value below 9.2e18.");
        }
        params->peaks_gsize = (int64_t) gs;
        break;
      }
      case PEAKS_MIN_LEN:
        if (params->peaks_min_len != 0) {
          quit("--peaks-min-len has already been set.");
        }
        params->peaks_min_len = parse_num(optarg);
        if (params->peaks_min_len < 1) {
          quit("--peaks-min-len must be a positive integer.");
        }
        break;
      case PEAKS_MAX_GAP:
        if (params->peaks_max_gap != -1) {
          quit("--peaks-max-gap has already been set.");
        }
        params->peaks_max_gap = parse_num(optarg);
        if (params->peaks_max_gap < 0) {
          quit("--peaks-max-gap cannot be a negative value.");
        }
        break;
      case PEAKS_SPLIT:
        if (params->peaks_split_prom != 0.0) {
          quit("--peaks-split has already been set.");
        }
        params->peaks_split_prom = parse_dbl(optarg);
        if (params->peaks_split_prom <= 0.0 || params->peaks_split_prom >= 1.0) {
          quit("--peaks-split must be between 0 and 1 (exclusive).");
        }
        break;
      case PEAKS_DIR:
        if (params->peaks_dir != NULL) {
          quit("--peaks-dir has already been set.");
        }
        params->peaks_dir = optarg;
        if (!check_dir(params->peaks_dir)) {
          quit("Incorrect directory provided to --peaks-dir.");
        }
        break;
      case PEAKS_EXT:
        if (params->peaks_ext != NULL) {
          quit("--peaks-ext has already been set.");
        }
        params->peaks_ext = optarg;
        if (strlen(params->peaks_ext) < 1) {
          quit("--peaks-ext cannot be an empty string.");
        }
        break;
      case PEAKS_QSCORE:
        if (params->peaks_qscore) {
          quit("--peaks-qscore has already been set.");
        }
        params->peaks_qscore = true;
        break;
      case QSCORE_EXT:
        if (params->qscore_ext != NULL) {
          quit("--qscore-ext has already been set.");
        }
        params->qscore_ext = optarg;
        if (strlen(params->qscore_ext) < 1) {
          quit("--qscore-ext cannot be an empty string.");
        }
        break;
      case TN5_FWD:
        if (params->tn5_fwd != TN5_FORWARD_SHIFT) {
          quit("--tn5-fwd has already been set.");
        }
        params->tn5_fwd = parse_num(optarg);
        break;
      case TN5_REV:
        if (params->tn5_rev != TN5_REVERSE_SHIFT) {
          quit("--tn5-rev has already been set.");
        }
        params->tn5_rev = parse_num(optarg);
        break;
      case OMIT_GC:
        if (params->omit_gc) {
          quit("--omit-gc has already been set.");
        }
        params->omit_gc = true;
        break;
      case OMIT_DEPTH:
        if (params->omit_depth) {
          quit("--omit-depth has already been set.");
        }
        params->omit_depth = true;
        break;
      case FAST:
        if (params->fast) {
          quit("--fast has already been set.");
        }
        params->omit_gc = true;    // About ~7-8% of the runtime with PE150.
        params->omit_depth = true; // About ~6-7% of the runtime with PE150.
        params->fast = true;       // About ~15-16% of the runtime with PE150.
        break;
      case THREADS:
        if (params->threads != 1) {
          quit("--threads has already been set.");
        }
        params->threads = parse_num(optarg);
        if (params->threads < 1) {
          quit("--threads must be a positive integer.");
        }
        break;
      case TITLE:
        if (params->title != NULL) {
          quit("--title has already been set.");
        }
        params->title = optarg;
        if (strlen(params->title) < 1) {
          quit("--title cannot be an empty string.");
        }
        break;
      case CONTINUE:
        if (!params->qerr) {
          quit("--continue has already been set.");
        }
        params->qerr = false;
        break;
      case VERBOSE:
        if (params->v && !params->vv) {
          params->vv = true;
        } else if (!params->v) {
          params->v = true;
        } else {
          quit("--verbose can only be set twice at most.");
        }
        break;
      case VERSION:
        printf("quaqc v%s\n", QUAQC_VERSION);
        exit(EXIT_SUCCESS);
      case HELP:
        help();
        exit(EXIT_SUCCESS);
      default:
        fputs("Encountered fatal error, exiting. Run quaqc -h for usage.\n", stderr);
        exit(EXIT_FAILURE);
    }
  }

  permute_argv_clone(params, argv_orig, argv, argc);
  free(argv_orig);

  if (optind == argc) quit("Missing input BAMs.");
  params->flag_n = optind - 1;
  sample_count = argc - optind;

  if (params->quant_f != NULL && peak_bed == NULL) {
    // Quant needs one peak set shared by all samples, so skip it.
    if (params->call_peaks) {
      warn("--quant needs a shared peak set via --peaks; quant skipped (peaks still called).");
      params->quant_f = NULL;
    } else {
      quit("--quant requires --peaks to be set.");
    }
  }

  if (params->quant_f != NULL) {
    quant = init_quant(sample_count);
    for (int i = 0; i < sample_count; i++) {
      if (params->quant_pn) {
        // Hand-rolled basename: skip the dependency on libgen.h's basename(3),
        // which may return a pointer into internal static storage.
        const char *_arg   = argv[optind + i];
        const char *_slash = strrchr(_arg, '/');
        quant->file_names[i] = strdup(_slash ? _slash + 1 : _arg);
        if (strlen(quant->file_names[i]) > 3 && strcmp(quant->file_names[i] + (strlen(quant->file_names[i]) - 4), ".bam") == 0) {
          quant->file_names[i][strlen(quant->file_names[i]) - 4] = 0;
        }
      } else {
        quant->file_names[i] = strdup(argv[optind + i]);
      }
    }
    params->peaks = bed_read(peak_bed, quant);
    if (params->peaks == NULL) {
      quit("Failed to read --peaks.");
    }
    params->peaks_n = bed_n(params->peaks);
    alloc_quant_counts(quant);
  } else if (peak_bed != NULL) {
    params->peaks = bed_read(peak_bed, NULL);
    if (params->peaks == NULL) {
      quit("Failed to read --peaks.");
    }
    params->peaks_n = bed_n(params->peaks);
    bed_unify(params->peaks);
  }

  if (params->quant_frag && params->quant_ins) {
    quit("--quant-frag and --quant-ins cannot be used together.");
  }
  if ((params->bg_rpm || params->bg_rpm_peaks || params->bg_scale != 1.0) && !params->bedGraph && !params->bigwig) {
    quit("--bedGraph-scale, --bedGraph-rpm and --bedGraph-rpm-peaks require --bedGraph or --bigWig.");
  }
  if (params->bg_rpm && params->bg_rpm_peaks) {
    quit("--bedGraph-rpm and --bedGraph-rpm-peaks cannot be used together.");
  }
  if (params->bg_rpm_peaks && params->peaks == NULL) {
    quit("--bedGraph-rpm-peaks requires --peaks.");
  }
  if ((params->frags_tn5_fwd || params->frags_tn5_rev) && !params->frags) {
    quit("--frags-tn5 can only be used with --frags.");
  }
  if (params->chrom_sizes != NULL && !params->frags) {
    quit("--chrom-sizes can only be used with --frags.");
  }
  if (params->frags) {
    if (params->save) quit("--keep cannot be used with --frags.");
    // A fragment becomes a read pair spanning it, with no sequence or MAPQ,
    // and its ends are already Tn5-adjusted.
    params->omit_gc = true;
    if (!params->quant_frag) params->quant_ins = true;
    params->qlen_min = 0;
    params->qlen_max = params->flen_max;
    params->tn5_fwd = params->tn5_rev = 0;
    if (params->trg != NULL && strcmp(params->rg_tag, DEFAULT_RG_TAG) == 0) {
      params->rg_tag = params->sc_tag;
    }
  }

  if (params->fhist_max == 0) {
    params->fhist_max = params->flen_max;
  }
  if (params->qhist_max == 0) {
    params->qhist_max = params->qlen_max;
  }

  if (params->lenient) {
    params->use_dups = true;
    params->use_nomate = true;
    params->mapq = 10;
    params->use_dovetail = true;
  }

  if (params->strict) {
    params->flen_min = 50;
    params->flen_max = 150;
    params->mapq = 40;
  }

  if (params->nbr && params->strict) {
    quit("--strict and --nbr cannot be set simultaneously.");
  }
  if (params->nfr && params->strict) {
    quit("--strict and --nfr cannot be set simultaneously.");
  }
  if (params->nbr && params->nfr) {
    quit("--nfr and --nbr cannot be set simultaneously.");
  }
  if (params->nbr && params->footprint) {
  // TODO: Potentially change this if I remove --tss-qlen=0 from --nbr.
    quit("--nbr and --footprint cannot be set simultaneously.");
  }
  if (params->low_mem && params->footprint) {
    quit("--low-mem and --footprint cannot be set simultaneously.");
  }
  if (params->nfr && params->chip) {
    quit("--nfr and --chip cannot be used simultaneously.");
  }
  if (params->nbr && params->chip) {
    quit("--nbr and --chip cannot be used simultaneously.");
  }
  if (params->footprint && params->chip) {
    quit("--footprint and --chip cannot be used simultaneously.");
  }
  if (params->low_mem && params->chip) {
    quit("--low-mem and --chip cannot be used simultaneously.");
  }

  if (params->nfr) {
    params->flen_max = 120;
    params->tn5_shift = true;
  }
  if (params->nbr) {
    params->flen_min = 150;
    params->flen_max = 1000;
    params->tss_qlen = 0;
  }
  if (params->footprint) {
    params->tss_size = 501;
    params->tss_qlen = 1;
    params->tn5_shift = true;
  }
  if (params->low_mem) {
    params->tss_size = 1;
    params->qhist_max = 1;
    params->fhist_max = 1;
    params->depth_max = 1;
  }
  if (params->chip) {
    if (params->tss != NULL) {
      quit("--chip and --tss cannot be used simultaneously.");
    }
    if (peak_bed == NULL) {
      quit("--peaks must be set when using --chip.");
    }
    params->tss = bed_read(peak_bed, NULL);
    params->tss_fn = peak_bed;
    if (params->tss == NULL) {
      quit("Failed to read --peaks.");
    }
    // TODO: Ajust this further to only count ranges
    // overlapping effective genome.
    params->tss_n = bed_n(params->tss);
    params->tss_size = 5001;
    params->tss_qlen = 0;
  }

  // The shift still applies to --call-peaks and per-cell insertion sites.
  if (params->tn5_shift && params->tss_qlen == 0 && !params->call_peaks && !params->sc) {
    msg("Warning: --tss-tn5 is ignored when --tss-qlen=0.\n");
  }

  if (params->tlist != NULL && params->blist != NULL) {
    quit("--target-list and --blacklist cannot both be used.");
  }

  if (params->omit_depth) params->depth_max = 0;

  if (params->sc && params->tss_fn != NULL) {
    params->sc_tss = bed_read(params->tss_fn, NULL);
    if (params->sc_tss == NULL) quit("Failed to read '%s'.", params->tss_fn);
  }

  if (params->tss != NULL) {
    int up = params->tss_size / 2, down = params->tss_size;
    down = down / 2 + down % 2 - 1;
    bed_resize(params->tss, (hts_pos_t) up, (hts_pos_t) down);
    int n_ovs = bed_remove_overlaps(params->tss);
    if (n_ovs) {
      msg("Warning: Removed %'d overlapping ranges in --tss.\n", n_ovs);
      params->tss_n -= n_ovs;
    }
  } else {
    params->tss_size = 0;
  }

  if (mito_n == -1) {
    mito_n = str_split(default_mito, mito, ',', 1024);
    int d;
    params->mito = str_hash_init(mito, mito_n, &d);
  }
  if (pltd_n == -1) {
    pltd_n = str_split(default_pltd, pltd, ',', 1024);
    int d;
    params->pltd = str_hash_init(pltd, pltd_n, &d);
  }
  if (params->keep_ext == NULL) params->keep_ext = DEFAULT_BAM_EXT;
  if (params->out_ext == NULL) params->out_ext = DEFAULT_OUT_EXT;
  if (params->bg_ext == NULL) params->bg_ext = DEFAULT_BG_EXT;
  if (params->bw_ext == NULL) params->bw_ext = DEFAULT_BW_EXT;
  if (params->bed_ext == NULL) params->bed_ext = DEFAULT_BED_EXT;
  if (params->sc_ext == NULL) params->sc_ext = DEFAULT_SC_EXT;
  if (params->frags_out_ext == NULL) params->frags_out_ext = DEFAULT_FRAGS_OUT_EXT;
  if (params->peaks_ext == NULL) params->peaks_ext = DEFAULT_PEAKS_EXT;
  if (params->qscore_ext == NULL) params->qscore_ext = DEFAULT_QSCORE_EXT;
  if (params->peaks_extsize == 0) params->peaks_extsize = DEFAULT_PEAKS_EXTSIZE;
  if (params->peaks_llocal == 0) params->peaks_llocal = DEFAULT_PEAKS_LLOCAL;
  if (params->peaks_qval == 0.0) params->peaks_qval = DEFAULT_PEAKS_QVAL;

  // Before init_json(), so a bad input does not leave a truncated JSON file.
  check_inputs(argv + optind, sample_count);
  check_output_paths(argv + optind, sample_count, params);
  if (params->summary_f != NULL) summary_rows = alloc(sizeof(char *) * sample_count);

  time_t time_start = time(NULL);

  if (params->json != NULL && init_json(params)) {
    quit("Failed to create JSON file.");
  }
  if (params->bigwig && bigwig_init() != 0) {
    quit("Failed to initialise libBigWig.");
  }

  if (params->threads > sample_count) {
    params->io_threads = params->threads - sample_count;
    params->threads = sample_count;
    params->tpool.pool = hts_tpool_init(params->io_threads);
    if (params->tpool.pool == NULL) {
      warn("Failed to create BGZF thread pool, continuing without it.");
      params->io_threads = 0;
    }
  }
  threads = alloc(sizeof(pthread_t) * params->threads);

  results = alloc(sizeof(*results) * params->threads);
  for (int i = 0; i < params->threads; i++) {
    results[i] = init_results(params);
  }

  int *tind = alloc(sizeof(int) * params->threads);
  for (int i = 0; i < params->threads; i++) {
    tind[i] = i;
    if (pthread_create(&threads[i], NULL, quaqc_thread_handler, &(tind[i]))) {
      quit("Failed to create thread#%d", i + 1);
    }
  }
  for (int i = 0; i < params->threads; i++) {
    if (pthread_join(threads[i], NULL)) {
      quit("Failed to terminate thread#%d", i + 1);
    }
  }
  free(tind);

  // All files using the pool are closed by now.
  if (params->tpool.pool != NULL) {
    hts_tpool_destroy(params->tpool.pool);
    params->tpool.pool = NULL;
  }
  if (params->bigwig) bigwig_cleanup();

  if (params->quant_f != NULL) write_quant_table(params, quant);
  if (summary_rows != NULL) {
    if (write_summary(params, summary_rows, sample_count)) quit("Failed to write the summary table.");
    for (int i = 0; i < sample_count; i++) free(summary_rows[i]);
    free(summary_rows);
  }

  if (params->json != NULL && finish_json()) {
    quit("Failed to finish generation of JSON file.");
  }

  if (params->v) {
    time_t time_end = time(NULL);
    fputc('\n', stderr);
      fprintf(stderr, "Done. Processed %'d sample%s (%'d successfully) in ", sample_count, pluralize(sample_count), sample_success);
    print_time(difftime(time_end, time_start));
    if (params->json != NULL) {
      msg("All QC results saved in JSON output: ");
      if (strcmp(params->json, "-") == 0) {
        msg("/dev/stdout\n");
      } else {
        msg("%s\n", params->json);
      }
    }
    print_mem();
  }

  for (int i = 0; i < params->threads; i++) {
    destroy_results(results[i]);
  }
  free(results);
  destroy_params(params);
  free(threads);
  destroy_quant(quant);

  return EXIT_SUCCESS;

}

int main(int argc, char *argv[]) {
  return quaqc_main(argc, argv);
}

