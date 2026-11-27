# quaqc JSON output

Using `-J/--json FILE`, quaqc saves the QC reports of every sample in a run to
a single JSON file. This contains everything in the text reports, plus the
full histograms used to calculate them (alignment size, fragment size, MAPQ,
GC content and read depth) and the TSS pileup. The file is gzipped if its
name ends in `.gz`, and `-J-` writes it to standard output instead. (The
companion R package [quaqcr](https://github.com/bjmt/quaqcr) can read these
files directly.)

Note that if quaqc stops because a sample triggers an error, the JSON file can
be left incomplete. Use `-c/--continue` to have samples which fail recorded as
such (see below) and the rest of the run carry on. (Problems with the input
files themselves, such as a missing BAM, are caught before the JSON file is
created.)

## Top level

```json
{
  "quaqc_version": "1.8",
  "quaqc_run_title": "",
  "quaqc_args": "-P peak.bed -T tss.bed --json qc.json reads.bam",
  "quaqc_time_start": "2026-11-26 12:07:56 GMT",
  "quaqc_params": { ... },
  "quaqc_reports": [ { ... }, { ... } ],
  "quaqc_time_end": "2026-11-26 12:07:58 GMT",
  "quaqc_max_bytes": 3473408
}
```

| Key | Description |
| --- | --- |
| `quaqc_version` | Version of quaqc used. |
| `quaqc_run_title` | Title given with `-i/--title` (empty if none). |
| `quaqc_args` | The command line options, minus the BAM files. |
| `quaqc_time_start`, `quaqc_time_end` | When the run started and finished. |
| `quaqc_params` | The settings used for the run (see below). |
| `quaqc_reports` | One entry per sample (see below). |
| `quaqc_max_bytes` | Peak memory usage in bytes. |

## quaqc_params

These reflect the final settings after any presets (`--fast`, `--lenient`,
`--nfr` and so on) have been applied. Every value is a number or a boolean,
except `read_groups_tag` and `sc_tag` (strings), `chrom_sizes` and
`sc_whitelist` (file paths, or null when unset), and `peaks_gsize` (a number,
or null).

| Key | Option |
| --- | --- |
| `sample_n` | Number of input files (BAMs, or fragments files with `--frags`). |
| `target_seqs`, `target_seqs_n` | `-n/--target-names` given, and how many names. |
| `peak_bed`, `peak_bed_n` | `-P/--peaks` given, and how many peaks. |
| `tss_bed`, `tss_bed_n` | `-T/--tss` given, and how many TSSs. |
| `target_list_bed`, `target_list_bed_n` | `-t/--target-list` given, and how many ranges. |
| `blacklist_bed`, `blacklist_bed_n` | `-b/--blacklist` given, and how many ranges. |
| `read_groups`, `read_groups_n` | `-r/--rg-names` or `-R/--rg-list` given, and how many read groups. |
| `read_groups_tag` | `--rg-tag` (`"RG"` by default). |
| `mapq_min` | `-q/--mapq` |
| `alignment_size_min`, `alignment_size_max` | `--min-qlen`, `--max-qlen` |
| `fragment_size_min`, `fragment_size_max` | `--min-flen`, `--max-flen` |
| `alignment_histogram_max`, `fragment_histogram_max`, `depth_histogram_max` | `--max-qhist`, `--max-fhist`, `--max-depth` |
| `tss_histogram_size`, `tss_read_size`, `tss_tn5_shift` | `--tss-size`, `--tss-qlen`, `--tss-tn5` |
| `use_secondary_alignments` | `-2/--use-secondary` |
| `use_supplementary_alignments` | `--use-chimeric` |
| `use_improper_mates` | `-N/--use-nomate` |
| `use_duplicates` | `-d/--use-dups` |
| `no_se` | `--no-se` |
| `use_dovetails` | `-D/--use-dovetails` |
| `use_all` | `-A/--use-all` |
| `no_quaqc_reports` | `-0/--no-output` |
| `save_filtered_bam` | `-S/--keep` |
| `omit_gc_stats`, `omit_depth_stats` | `--omit-gc`, `--omit-depth` |
| `bedGraph`, `bedGraph_qlen`, `bedGraph_tn5` | `-B/--bedGraph`, `--bedGraph-qlen`, `--bedGraph-tn5` |
| `bed`, `bed_ins`, `bed_tn5` | `-e/--bed`, `--bed-ins`, `--bed-tn5` |
| `quant`, `quant_ins`, `quant_tn5`, `quant_pn` | `-Q/--quant`, `--quant-ins`, `--quant-tn5`, `--quant-pn` |
| `call_peaks`, `peaks_qscore` | `--call-peaks`, `--peaks-qscore` |
| `peaks_extsize`, `peaks_llocal`, `peaks_qval` | `--peaks-extsize`, `--peaks-llocal`, `--peaks-qval` |
| `peaks_gsize` | `--peaks-gsize`, or null when the effective nuclear genome size is used. |
| `peaks_min_len`, `peaks_max_gap` | `--peaks-min-len`, `--peaks-max-gap` (the values actually used, defaults included). |
| `peaks_split` | `--peaks-split` (0 when not splitting). |
| `frags`, `chrom_sizes` | `--frags`, and the `--chrom-sizes` file (or null). |
| `frags_out` | `--frags-out` |
| `frags_tn5_fwd`, `frags_tn5_rev` | `--frags-tn5` |
| `mapq_255` | `--mapq-255` |
| `quant_frag` | `--quant-frag` |
| `bedGraph_scale`, `bedGraph_rpm`, `bedGraph_rpm_peaks` | `--bedGraph-scale` (1 when unset), `--bedGraph-rpm`, `--bedGraph-rpm-peaks` |
| `bigWig` | `--bigWig` |
| `summary` | `--summary` was given |
| `sc`, `sc_tag`, `sc_min_frags` | `--sc`, `--sc-tag`, `--sc-min-frags` |
| `sc_whitelist` | `--sc-whitelist` file (null when unset) |
| `tn5_fwd`, `tn5_rev` | `--tn5-fwd`, `--tn5-rev` |
| `fast_mode`, `low_mem_mode`, `lenient_mode`, `strict_mode`, `nfr_mode`, `nbr_mode`, `footprint_mode`, `chip_mode` | Whether each preset was used. |
| `quit_on_sample_error` | `false` if `-c/--continue` was used. |
| `verbose`, `very_verbose` | `-v/--verbose` (given once or twice). |
| `threads_n` | `-j/--threads`, as requested. |

## quaqc_reports

Each entry looks like this:

```json
{
  "sample": "reads.bam",
  "status_success": true,
  "report": { ... }
}
```

If quaqc fails to process a sample (and `-c/--continue` was used), then
`status_success` is `false` and `report` is `null`. Note that with `-j/--threads`
the reports are added as samples finish, so they are not necessarily in the
same order as the input BAMs.

A report has the following layout, described piece by piece below.

```
report
├── time_start, time_end
├── genome_stats
│   ├── total       ─┬─ genome_wide, nuclear, mitochondrial, plastidic
│   └── effective   ─┘    (each: seq_n, seq_size)
├── unfiltered_read_stats
│   ├── total       (reads, unmapped, mapped, blacklisted, not_in_whitelist)
│   └── effective   (mapped_n, plus nuclear, mitochondrial, plastidic)
├── filtered_read_stats
│   ├── nuclear
│   │   ├── alignment, fragment, library_complexity, mapq
│   │   ├── depth, gc
│   │   └── peaks, tss
│   ├── mitochondrial
│   └── plastidic
├── sequences   (one entry per sequence with mapped reads)
└── barcodes    (--sc only, otherwise null)
```

### genome_stats

`total` covers every sequence in the BAM header, whereas `effective` only
counts what is left after `-n/--target-names`, `-t/--target-list` and
`-b/--blacklist` (`seq_size` is then the number of bases remaining, i.e. the
effective genome size). Sequences are split into nuclear, mitochondrial
(`-m`) and plastidic (`-p`) groups.

### unfiltered_read_stats

| Key | Description |
| --- | --- |
| `total.reads`, `total.unmapped`, `total.mapped` | Counts from the BAM index. |
| `total.blacklisted` | Mapped reads which were not considered: outside the target list, overlapping the blacklist, from another read group, or on a sequence excluded by `-n`. |
| `total.not_in_whitelist` | Mapped reads left out because their barcode (or lack of one) is not in `--sc-whitelist`, counted here rather than as blacklisted; 0 without a whitelist. |
| `effective.mapped_n` | Mapped reads on the sequences considered (including those then excluded by the target list, blacklist or read groups). |
| `effective.{nuclear,mitochondrial,plastidic}` | For those same reads, split by sequence type: `n`, `duplicated`, `single_end`, `paired_end`, `properly_mated`, `primary_alignments`, `duplicated_primary_alignments`, `non_redundant_fraction` (primary alignments which are not duplicates, out of all primary alignments), `secondary_alignments` and `supplementary_alignments`. |

### filtered_read_stats: nuclear

These are all calculated from the nuclear reads which pass every filter.

| Section | Keys |
| --- | --- |
| `alignment` | `passing_filters`, then `size_average`, `size_min`, `size_1st_pctile`, `size_sd`, `size_99th_pctile`, `size_max` and `size_histogram`. The size is that of the aligned part of the read (so soft-clipped bases are not included). |
| `fragment` | The same keys, for fragment sizes (from the template length of properly paired reads, counted once per pair), plus the size class fractions (`nucleosome_free_fraction`, `mononucleosome_fraction`, `dinucleosome_fraction`, `trinucleosome_fraction`) and `mono_to_nfr_ratio`. |
| `library_complexity` | `fragments`, `distinct`, `nrf`, `pbc1` and `pbc2`, from fragment positions (duplicate flags are ignored), within each barcode with `--frags`, `--sc` or `--sc-whitelist`. The ratios are null when their denominator is zero (see below). |
| `mapq` | `no_mapq_n` (alignments with a MAPQ of 255, i.e. unavailable; always 0 with `--mapq-255`), then `score_average`, `score_min`, `score_1st_pctile`, `score_sd`, `score_99th_pctile`, `score_max` and `score_histogram`. The scores exclude MAPQ 255 unless `--mapq-255` is set, though the histogram includes it. |
| `depth` | `genome_cov` (fraction of the effective nuclear genome with a depth of at least 1), `read_depth_average`, `depths_min`, `depths_1st_pctile`, `depths_sd`, `depths_99th_pctile`, `depths_max` and `depths_histogram` (positions per depth). |
| `gc` | `pct_average` (GC content of all aligned bases, as a percentage), then `pct_min`, `pct_1st_pctile`, `pct_sd`, `pct_99th_pctile`, `pct_max` and `pct_histogram` (alignments per GC percentage, rounded to the nearest whole number). |
| `peaks` | `called` (`true` if the peaks are from `--call-peaks` rather than `-P/--peaks`; when both are given, FRiP uses the `-P` peaks), `n` (with overlapping peaks merged, even with `--quant`), `coverage` (fraction of the effective nuclear genome within peaks) and `fraction_of_reads_in_peaks`. |
| `tss` | `n`, `tss_enrichment_score` and `tss_pileup` (read pileup by position relative to the TSS). |

`alignment`, `fragment` and `depth` also have `addn_stats_are_suspect`, which
is `true` when some values were larger than the histogram allows (see
`--max-qhist`, `--max-fhist` and `--max-depth`), meaning the statistics
derived from that histogram are not exact. In the case of `depth`,
`read_depth_average` is then estimated from the total aligned bases and the
effective genome size instead.

The 1st and 99th percentiles are the smallest values for which more than 1%
(or 99%) of observations are equal or lower, and the standard deviations are
population standard deviations. (The GC content SD is taken around
`pct_average`, rather than around the mean of the histogram.)

### filtered_read_stats: mitochondrial and plastidic

A short summary for each: `alignments_passing_filters`,
`alignment_size_average`, `read_depth_average` (aligned bases divided by the
effective size of those sequences, counting each fragment once with
`--frags`), `fragments_passing_filters`, `fragment_size_average`,
`mapq_score_average` and `gc_pct_average`.

### sequences

One entry for every sequence in the BAM header with at least one mapped read,
in header order:

| Key | Description |
| --- | --- |
| `name`, `type` | Sequence name, and `"nuclear"`, `"mitochondrial"` or `"plastidic"`. |
| `size`, `effective_size` | Length, and length after `-n`, `-t` and `-b`. |
| `reads` | Mapped reads considered (0 if the sequence was excluded by `-n`). |
| `blacklisted` | Mapped reads not considered (see `unfiltered_read_stats.total.blacklisted`). |
| `duplicated` | Reads among `reads` flagged as duplicates. |
| `passing_filters`, `fragments_passing_filters` | Reads and fragments passing all filters. |
| `coverage` | Fraction of `effective_size` covered by passing reads (deletions included). |
| `read_depth_average` | Aligned bases of passing reads over `effective_size` (each fragment counted once with `--frags`). |

### barcodes

With `--sc`: `file` (path of the barcode table), `seen` (barcodes found),
`written` (barcodes in the table, see `--sc-min-frags`) and
`reads_without_tag` (also counted when `--sc-whitelist` leaves them out).
The table itself is described under `--sc` in the man page.

## Histograms

All histograms share the same format:

```json
"size_histogram": {
  "range": [ 0, 250 ],
  "x": [ 26, 27, 28 ],
  "y": [ 6, 4, 8 ]
}
```

`range` gives the smallest and largest possible value, and only values with a
non-zero count are listed: `x` holds the values and `y` their counts. The last
value in `range` also collects everything larger than it (for example, any
alignment longer than 250 bp is counted at 250). For `tss_pileup`, `x` is the
position relative to the TSS, from `-(tss_size / 2)` onwards.

## When values are null

| Value | When |
| --- | --- |
| `report` | The sample could not be processed. |
| `depth` fields except `genome_cov` | `--omit-depth` or `--fast` was used. `genome_cov` is then calculated from the bases spanned by passing reads (which, unlike the histogram, counts deletions as covered). |
| `gc` | `--omit-gc` or `--fast` was used, or the input is fragments files (`--frags`). |
| `fragment.mono_to_nfr_ratio` | No nucleosome-free fragments passed the filters. |
| `library_complexity.nrf`, `library_complexity.pbc1` | No fragments were counted. |
| `library_complexity.pbc2` | No fragment position was seen exactly twice. |
| `peaks` | Neither `-P/--peaks` nor `--call-peaks` was used, or `--call-peaks` (without `-P`) could not run for this sample because it had no usable nuclear sequence or no passing nuclear reads. |
| `tss` | `-T/--tss` was not used. |
| `barcodes` | `--sc` was not used. |

## Reading the JSON

In R, quaqcr's `parse_quaqc_file()` does all of the work. Otherwise, any JSON
parser will do. For example, in Python:

```python
import json

with open("qc.json") as f:
    qc = json.load(f)

for r in qc["quaqc_reports"]:
    if not r["status_success"]:
        continue
    nuc = r["report"]["filtered_read_stats"]["nuclear"]
    print(r["sample"], nuc["alignment"]["passing_filters"], nuc["depth"]["genome_cov"])
```
