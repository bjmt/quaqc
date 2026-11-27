% QUAQC(1) Version 1.8-dev | quaqc User Manual

# NAME

quaqc - Quick ATAC-seq QC

# SYNOPSIS

quaqc \[options] file1.bam \[file2.bam \[...]]

# DESCRIPTION

quaqc allows for ATAC-seq-specific quality control and read filtering of NGS
data with minimal processing time and extremely low memory overhead. Any number
of samples can be processed, using multiple threads if desired. quaqc outputs
a comprehensive set of aligned read metrics, including alignment size, fragment
size, percent duplicates, mapq scores, read depth, GC content, and others.
Although designed for ATAC-seq data, quaqc can also be used for other unspliced
DNA-seq experiments (such as ChIP-seq) as many of the metrics are related to
general sequencing quality. Non-nuclear aligned reads can also be separately
considered if so desired, helpful when determining the level of chloroplast
contamination in plant ATAC-seq.

When aligning ATAC-seq reads, it is recommended not to perform any filtering
before using quaqc, as well as marking duplicates and fixing mate coordinates
for paired end data. The BAM must also be coordinate sorted. This can all be
accomplished using `samtools` in the following manner during alignment:

    [bowtie2/etc ... ] \
        | samtools fixmate -m -u - - \
        | samtools sort -u - \
        | samtools markdup --write-index - file.bam

# OPTIONS

**-m** *STR*, **\--mitochondria**=*STR*
:   Comma-separated mitochondrial reference names (no spaces). This causes quaqc
    to skip reads mapping to these references for certain metrics. The remaining
    metrics will be merged for all matching references under a single set
    of metrics for "mitochondrial" reads. By default quaqc
    checks for references with names matching to chrM, ChrM, Mt and mitochondria.
    To skip this check entirely, simply provide an empty string (e.g. `-m ' '`).

**-p** *STR*, **\--plastids**=*STR*
:   This option behaves the exact same as the `--mitochondria` option. Metrics
    for all matching references will be merged under a single set of metrics
    for "plastidic" reads. By default quaqc checks for references with names
    matching to chrC, ChrC, Pt and chloroplast. To skip
    this check entirely, simply provide an empty string (e.g. `-p ' '`).

**-P** *FILE*, **\--peaks**=*FILE*
:   Filename of a BED file containing ranges that will be use to calculate
    the fraction of reads in peaks (FRIP). The impact on the runtime of
    quaqc when using this option is generally negligible. Can be gzipped.

**-T** *FILE*, **\--tss**=*FILE*
:   Filename of a BED file containing ranges that will be used to construct
    a vector of read densities around the center of the ranges.
    Afterwards a final TSS enrichment score (TES) is calculated by dividing
    the average read depth around the middle 10% of the ranges by the
    average read depth in the first 25% of the ranges. This function is
    strand-aware. If ranges are missing strand information, they are assumed
    to be on the forward/positive strand. The impact on the runtime of
    quaqc when using this option is generally negligible. Can be gzipped.

**-n** *STR*, **\--target-names**=*STR*
:   Comma-separated reference names that quaqc will be restricted to (no spaces).
    This can include reference names also provided to `--mitochondria`
    and `--plastids`. The effective genome size for metric calculations
    will also be adjusted. Using this option will also proportionally
    scale the runtime down to the fraction of the total genome being
    scanned, since quaqc will simply skip over the entire section of the
    BAM not containing matching reads.

**-t** *FILE*, **\--target-list**=*FILE*
:   Filename of a BED file containing ranges that quaqc will be restricted
    to. The effective genome size for metric calculations will also be
    adjusted. Cannot be used simultaneously with `--blacklist`. Can be gzipped.
    To be used for QC, reads must be fully contained within these ranges.

**-b** *FILE*, **\--blacklist**=*FILE*
:   Filename of a BED file containing ranges in which all read aligning to
    these regions are to be ignored by quaqc. The effective genome size for
    metric calculations will also be adjusted. Cannot be used simultaneously
    with `--target-list`. Can be gzipped. To be used for QC, reads must be
    fully outside these ranges.

**-r** *STR*, **\--rg-names**=*STR*
:   Comma-separated read group identifiers. This will cause quaqc to discard
    reads which do not have matching read group tags. Cannot be used
    simultaneously with `--rg-list`. If a BAM header does not contain any of
    the target read groups, the run will end with an error.

**-R** *STR*, **\--rg-list**=*STR*
:   Filename of a file containing read group identifiers, one per line. This
    will cause quaqc to discard reads which do not have a matching read group
    tag. Cannot be used simultaneously with `--rg-names`. If a BAM header does
    not contain any of the target read groups, the run will end with an error.
    Can be gzipped.

**\--rg-tag**=*STR*
:   Filter reads using a different SAM tag than the read group (RG) tag. This
    can be used, for example, to filter single-cell BAMs using the barcode (CB)
    tag. Please note that the SAM spec requires all possible RG groups to be
    encoded in the header, meaning quaqc can check that the provided groups
    from `--rg-list` exist in the BAM before starting. No such check is performed
    when using a different tag, meaning mistakes can lead to quaqc filtering
    out all reads.

**-2**, **\--use-secondary**
:   Do not filter out alignments marked with the secondary alignment flag
    for use in the calculation of metrics done after read filtering. Useful
    when you wish to include multi-mapped reads (such as when `bowtie2` is run
    with the `-k` flag).

**-N**, **\--use-nomate**
:   Do not filter out paired-end reads when it is properly mapped but
    its mate read is not (for use in the calculation of metrics done
    after read filtering). Note that quaqc gets fragment and mate
    information from the individual read metadata and SAM flags
    (i.e. it does not wait to see the corresponding read to know if it
    will be properly mapped or calculate the fragment size). Depending on the
    sequence aligner which created the BAM, this information may be
    absent without using `samtools fixmate` or equivalent. If this is
    the case, using this argument may be required to prevent quaqc from
    classifying all paired-ends as filtered.

**-d**, **\--use-dups**
:   Do not filter out duplicate reads for use in the calculation of metrics
    done after read filtering. Note that quaqc can only know if reads are
    duplicates based on their SAM flags, which may require use of
    `samtools markdup` or equivalent.

**\--use-chimeric**
:   Do not filter out alignments marked with the supplementary alignment flag
    for use in the calculation of metrics done after read filtering. Generally
    this argument should never be set outside of special cases.

**-D**, **\--use-dovetails**
:   Do not filter out dovetailing alignments from paired reads. Dovetailing
    is when a read end coordinate extends past the start coordinate of its mate.

**\--no-se**
:   Filter out single end (SE) reads, if a BAM happens to contain both SE and
    PE reads.

**-q** *INT*, **\--mapq**=*INT*
:   Filter out reads with a MAPQ below this value for use in the calculation
    of metrics done after read filtering. The default value is 30. Note that
    reads with MAPQ scores of 255 are classified as unscored and
    will ignore this setting.

**\--mapq-255**
:   Treat a MAPQ of 255 as a score rather than as missing, so these reads
    are included in the MAPQ stats (some aligners, such as STAR, use 255 for
    uniquely mapped reads).

**\--min-qlen**=*INT*
:   Filter out reads which cover fewer bases on the reference than this value
    for use in the calculation of metrics done after read filtering. The
    default value is 15.

**\--min-flen**=*INT*
:   Filter out paired-end reads with a fragment size below this value
    for use in the calculation of metrics done after read filtering. The
    default value is 15. Note that this argument is effectively ignored
    when `--use-nomate` is set.

**\--max-qlen**=*INT*
:   Filter out reads which cover more bases on the reference than this value
    for use in the calculation of metrics done after read filtering. The
    default value is 250.

**\--max-flen**=*INT*
:   Filter out paired-end reads with a fragment size higher than this value
    for use in the calculation of metrics done after read filtering. The
    default value is 2000. Note that this argument is effectively ignored
    when `--use-nomate` is set.

**-A**, **\--use-all**
:   Do not apply ANY filters to mapped reads. Note that unmapped reads
    are always ignored, no matter which options are set.

**\--max-depth**=*INT*
:   The maximum allowed value for the read depth histogram. Depths with
    a higher value than this will be counted as this value. The default
    is 100,000. Be aware that this value is used directly during memory
    allocation. To estimate how much memory will be used for the depths
    histogram, multiply the value by 8 bytes (e.g. the default uses 800 kB).
    If quaqc detects depth values equal to the set maximum during QC
    report generation, it will add a note warning that some depth values
    may have been truncated (which will result in incorrect stats). The
    average depth can be calculated without this data so is unaffected
    by this issue.

**\--max-qhist**=*INT*
:   The maximum allowed value for the covered bases per read histogram.
    Density values greater than this value will be reported as this value.
    The default is the value of `--max-qlen`. Be aware that this value is
    used directly during memory
    allocation. To estimate how much memory will be used for the read size
    histogram, multiply the value by 4 bytes (e.g. the default uses 1 kB).
    If quaqc detects size values equal to the set maximum during QC
    report generation, it will add a note warning that some size values
    may have been truncated (which will result in incorrect stats). The
    average size can be calculated without this data so is unaffected
    by this issue.

**\--max-fhist**=*INT*
:   The maximum allowed value for the fragment size histogram.
    Density values greater than this value will be reported as this value.
    The default is the value of `--max-flen`. Be aware that this value is
    used directly during memory
    allocation. To estimate how much memory will be used for the fragment size
    histogram, multiply the value by 4 bytes (e.g. the default uses 8 kB).
    If quaqc detects size values equal to the set maximum during QC
    report generation, it will add a note warning that some size values
    may have been truncated (which will result in incorrect stats). The
    average size can be calculated without this data so is unaffected
    by this issue.

**\--tss-size**=*INT*
:   The size of the density vector range generated when `--tss` is set, in bases.
    Ranges are first centered at their midpoints, then resized in both
    directions to a final width of the set value. The default is 2000.
    Be aware that this value is used directly during memory
    allocation. To estimate how much memory will be used for the TSS density
    values, multiply the value by 4 bytes (e.g. the default uses 8 kB).

**\--tss-qlen**=*INT*
:   The final size of adjusted read coordinates when generating the read
    density values when `--tss` is set. Reads are first set to size 1 (anchored
    from their five-prime ends), then resized in both directions to a final
    width of the set value. The default is 100. To prevent read resizing and
    instead use the actual coordinates of the reads, set this value to 0.

**\--tss-tn5**
:   When resizing reads as described in `--tss-qlen`, shift the 5-prime
    coordinates by +4 bp on the forward strand and -4 bp on the reverse strand.
    These defaults can be changed with `--tn5-fwd` and `--tn5-rev`.
    This option has no effect on the TSS pileup when `--tss-qlen` is set to 0.
    It also shifts the insertion sites used by `--call-peaks` and by the
    per-cell TSS enrichment of `--sc`, even when `--tss-qlen` is 0, and the
    same applies when it is set through `--nfr` or `--footprint`.

**\--omit-gc**
:   Skip GC content metrics. This can shave off a small percentage of the
    runtime for regular short read experiments (<10%). The savings may be
    more substantial for long read experiments, as quaqc has to iterate
    over every base in the alignments to count GC bases.

**\--omit-depth**
:   Skip generation of the read depths histogram. This can shave off a
    small percentage of the runtime for regular short read experiments (<10%).
    Genome coverage is still reported, from the bases spanned by passing reads
    (which, unlike the histogram, counts deletions as covered).
    The savings may be more substantial for long read experiments, as quaqc
    has to iterate over the entire alignment length to count per-base depths.

**-f**, **\--fast**
:   Set `--omit-gc` and `--omit-depth`, thus skipping the two metric which
    require iterating over the entire read lengths. Together this can shave off
    about 15% of the runtime for regular short read experiments. The savings
    may be more substantial for long read experiments.

**\--lenient**
:   Set `--use-nomate`, `--use-dups`, `--use-dovetails`, and `--mapq=10`. This
    relaxes the filtering parameters, allowing a greater number of reads to be
    counted for QC.

**\--strict**
:   Set `--min-flen=50`, `--max-flen=150`, and `--mapq=40`. This
    restricts the filtering parameters to keep only the highest quality
    reads.

**\--nfr**
:   Set `--no-se`, `--max-flen=120`, and `--tss-tn5`. These filters enrich for
    reads found within nucleosome free regions (NFR), as well as shifting the
    start sites to account for the Tn5 transposase insertion.

**\--nbr**
:   Set `--no-se`, `--min-flen=150`, `--max-flen=1000`, and `--tss-qlen=0`.
    These filters enrich for reads in nucleosome bound regions (NBR). In
    addition, the read coordinates are maintained as is when generating the
    TSS pileup.

**\--footprint**
:   Set `--tss-qlen=1`, `--tss-size=501`, and `--tss-tn5`. This generates a
    smaller TSS pileup with single base pair resolution  of Tn5 transposase
    insertion frequency.

**\--chip**
:   Set `--tss-qlen=0` and `--tss-size=5001`. Additionally, any BED file
    provided with the `--peaks` option is used for generating the pileup
    (which is normally generated from `--tss`).

**-o** *DIR*, **\--output-dir**=*DIR*
:   Directory where the QC reports will be saved. By default, these are
    saved in the same directory as the input BAMs. quaqc stops before
    processing any sample if two of its output files (from one sample or
    from samples sharing a name, such as x.bam and x.cram) would have the
    same path.

**-O** *STR*, **\--output-ext**=*STR*
:   Filename extension of the QC report, replacing the previous ".bam" of
    the input BAMs. By default ".quaqc.txt" is used.

**-0**, **\--no-output**
:   Suppress the generation of QC reports.

**-J** *FILE*, **\--json**=*FILE*
:   Save all QC reports for all samples into a single JSON file for further
    processing. This format, while not intended to be human readable, contains
    additional data such as the full alignment size, fragment size, GC content,
    mapq, and read depth histograms, as well as the TSS pileup. To save to
    standard output, provide `-J-`. To compress the output JSON, add the ".gz"
    extension to the supplied filename. Its layout is described in
    `doc/json.md` within the quaqc repository.

**\--summary**=*FILE*
:   Save a tab-separated table of headline metrics with one row per sample,
    in the order the samples were given: read and passing read counts, the
    duplicate, mitochondrial, plastid, blacklisted and (with
    `--sc-whitelist`) not-in-whitelist fractions, the average fragment size,
    the nucleosome-free fraction and mono/NFR ratio, NRF, PBC1 and PBC2,
    genome coverage, and the number of peaks, FRiP and TSS enrichment when
    `--peaks`/`--call-peaks` and `--tss` are used. Values are the same as in
    the JSON, unavailable ones (and every value of a sample which failed with
    `-c`) are written as NA, and no pass or fail thresholds are applied. The
    table starts with `#` lines describing it for MultiQC, so a file named
    e.g. `quaqc_mqc.tsv` is shown as a table by MultiQC without any plugin;
    other tools can skip these lines as comments. Gzipped if FILE ends in
    ".gz" (MultiQC cannot read it then).

**-S**, **\--keep**
:   Save the nuclear reads passing all filters in a new BAM. This will
    significantly slow down quaqc.

**-k** *DIR*, **\--keep-dir**=*DIR*
:   By default, when `--keep` is set a new filtered BAM is
    created in the same directory as the input BAM. Setting this will
    change the final directory where the new BAM will be written.

**-K** *STR*, **\--keep-ext**=*STR*
:   By default, when `--keep` is set a new filtered BAM is
    created with the text ".filt.bam" appended to the file name. Use this
    argument to change it. If an existing ".bam" or ".cram" extension
    exists, it will be stripped.

**-B**, **\--bedGraph**
:   Output a BGZF-compressed bedGraph of the alignments passing all filters
    within target regions. The file remains a valid gzip stream readable by
    `gzip -dc`/`zcat`/zlib, and is additionally indexable with
    `tabix -s 1 -b 2 -e 3 sample.bedGraph.gz`. Records are written on the
    fly using little memory, and each range runs until the score changes,
    so adjacent ranges never share a score. Scaled values (see
    `--bedGraph-scale`) are written with nine significant digits.

**\--bedGraph-qlen**=*INT*
:   When outputting the alignments in bedGraph format, they are resized from
    the 5-prime position. This option controls the final size of the 5-prime
    centered alignment. To instead use the original start and end coordinates
    of the alignment, set this option to 0.

**\--bedGraph-tn5**
:   Shift the 5-prime alignment coordinates of each read when generating the
    bedGraph to account for the transposase offset (+4/-4), as per the
    `--tss-tn5` option.

**\--bedGraph-dir**=*DIR*
:   As per the `--keep-dir` option, change the output directory of the 
    bedGraph files.

**\--bedGraph-ext**=*STR*
:   As per the `--keep-ext` option, change the default bedGraph filename
    extension. Extensions not ending in ".gz" or
    ".bgz" give a plain text file instead.

**\--bedGraph-scale**=*NUM*
:   Multiply the bedGraph values by NUM.

**\--bedGraph-rpm**
:   Scale the bedGraph values to reads per million passing nuclear reads
    (combined with `--bedGraph-scale` if both are set). The bedGraph is
    rewritten once at the end of each sample, as the total is only known then.

**\--bedGraph-rpm-peaks**
:   As per `--bedGraph-rpm`, but scale to reads per million passing nuclear
    reads in `--peaks` (the FRiP numerator), which makes tracks comparable
    between samples with different signal-to-noise. Requires `--peaks`.

**\--bigWig**
:   Output the read density track as a bigWig, with or without `-B`. It is
    made from the same values as the bedGraph, so the `--bedGraph-qlen`,
    `--bedGraph-tn5`, `--bedGraph-scale`, `--bedGraph-rpm` and
    `--bedGraph-rpm-peaks` options apply to it too, and it is written at the
    end of each sample (when only the bigWig is requested, the bedGraph goes
    to a temporary file next to it). Sequences are listed in the order of the
    BAM header, unless there are more than 32,767 of them and they are not
    sorted by name, in which case they are written in name order. Values are
    stored as 32-bit floats, as in all bigWigs.

**\--bigWig-dir**=*DIR*
:   As per the `--keep-dir` option, change the output directory of the
    bigWig files.

**\--bigWig-ext**=*STR*
:   As per the `--keep-ext` option, change the default bigWig filename
    extension (.bw).

**\--bed**
:   Output a BGZF-compressed BED6 file of the alignments passing all filters
    within target regions. The file is gzip-readable and `tabix`-indexable
    (`tabix -s 1 -b 2 -e 3 sample.bed.gz`). The name field contains the read
    name, with an additional "/1" or "/2" appended to the first and second
    mates of PE reads. Alignments are printed in the same order they are
    present in the BAM, thus they can be assumed to be coordinate sorted.

**\--bed-ins**
:   Modify the BED output to instead print out the exact insertion coordinates
    (i.e. the 5-prime ends of the alignments) in BED3 format. In order to
    maintain a coordinate sorting, the order of insertion coordinates
    will not match the original order of alignments in the BAM.

**\--bed-tn5**
:   Shift the 5-prime alignment coordinates of each read when generating
    the BED file to account for the transposase offset (+4/-4), as per the
    `--tss-tn5` option. Shifted reads are kept at least 1 bp long and
    within their sequence, so very short reads still give valid ranges.

**\--bed-dir**
:   As per the `--keep-dir` option, change the output directory of the 
    BED files.

**\--bed-ext**=*STR*
:   As per the `--keep-ext` option, change the default BED filename
    extension. Extensions not ending in ".gz" or
    ".bgz" give a plain text file instead.

**\--frags-out**
:   Output a fragments file of properly paired reads passing all filters
    except the duplicate one (judged by the leftmost mate of each pair alone),
    in the format used by Cell Ranger and read by `--frags`:
    `chrom start end barcode count`, sorted by position. Each pair
    is counted once, with `count` the number of copies of the fragment within
    its barcode (duplicates included), and the barcode taken from `--sc-tag`
    (or "." when absent). The ends are Tn5-shifted by `--tn5-fwd` and
    `--tn5-rev` as in Cell Ranger, so fragments are 8 bp shorter than their
    pairs by default.

**\--frags-out-dir**=*DIR*
:   As per the `--keep-dir` option, change the output directory for the
    fragments files.

**\--frags-out-ext**=*STR*
:   As per the `--keep-ext` option, change the default fragments file
    extension (.fragments.tsv.gz). Extensions not ending in ".gz" or
    ".bgz" give a plain text file instead.

**\--quant**=*FILE*
:   Output a TSV file of counts of reads in the provided peaks (`--peaks`) BED
    file. Ending the filename with ".gz" will cause quaqc to gzip the file.
    The first column in the file are peak names. If these are lacking from the
    peaks BED file, or if the name field has the empty placeholder ".", then
    the peak coordinates in the format "chromosome:start-end" are used instead.
    After this, the following columns contain the counts for the samples, in
    the order that they are provided to quaqc. Each count comes from a passing
    nuclear read which at least partially overlaps a range in the peaks BED.

**\--quant-ins**
:   Instead of simply counting a read if it partially overlaps anywhere in
    its range, a read only counts as overlapping if its 5-prime coordinates
    (the insertion sites) are within a peak range.

**\--quant-tn5**
:   Shift the 5-prime alignment coordinates of each read to account for
    the transposase offset (+4/-4), as per the `--tss-tn5` option,
    before it is used to check for an overlap with a peak range. This option
    is applied before `--quant-ins`, if that is used.

**\--quant-frag**
:   Count each fragment once, by its span, instead of each read. Proper pairs
    are counted through their leftmost mate. Single-end reads, reads whose
    mate is unmapped and pairs which are not properly paired (with
    `--use-nomate` or `--lenient`) are counted by their own alignment, the
    latter once through the first mate (R1). Cannot be combined with
    `--quant-ins`.

**\--quant-pn**
:   By default, the full filename and any directories included in the provided
    sample paths are printed in the output counts TSV. When this option is set,
    any directory names in the provided path are removed and if the file ends
    with ".bam" the extension is stripped, providing a prettier sample name
    in the output file.

**\--call-peaks**
:   Call peaks for each sample using a MACS3-style, no-control algorithm, writing
    them to a BGZF-compressed ENCODE narrowPeak file (one peak set per input BAM,
    saved as `<sample>.narrowPeak.gz`). Despite the BGZF compression the file is
    still a valid Gzip stream, and so can be both read with `gzip`/`zcat` and
    indexed with `tabix -p bed`. Briefly, a Tn5-insertion pileup is built using a
    fixed extension window, a local Poisson background (lambda) is estimated from
    the genome-wide insertion rate and an `llocal` window, and the resulting
    p-values are converted to q-values using a genome-wide Benjamini-Hochberg
    correction. The effective genome size used for both the background rate and
    the q-value correction is, by default, the effective nuclear genome size
    reported by quaqc (the summed nuclear chromosome sizes, accounting for
    `--target-list`/`--blacklist`, with organelles excluded); it can be
    overridden with `--peaks-gsize` (e.g. to a mappable genome size matching
    `macs3 callpeak -g`). The QC pass records one insertion site per passing
    nuclear read (4 bytes each) for peak calling, so the BAM is only read once;
    with `--low-mem` the BAM is instead re-read (twice, one chromosome at a
    time). The insertion site is the 5-prime end of each read, which, as with
    `macs3 callpeak` on a BAM, is not Tn5-shifted by default; it is shifted by
    `--tn5-fwd`/`--tn5-rev` only when `--tss-tn5` is set (which `--nfr` and
    `--footprint` also do, and which applies even with `--tss-qlen=0`), so
    adding one of these options moves the called peaks slightly. When `--peaks`
    is *not* provided, the called peaks also become the peak set used for the
    fraction of reads in peaks (FRIP) in the report and JSON. In that case a
    read counts towards FRIP when its insertion site falls inside a called
    peak, whereas with `--peaks` any overlap between the aligned read and a
    peak counts, so the two FRIP values are not directly comparable (the
    insertion-based one is usually lower for the same peaks). When `--peaks` *is*
    provided it takes precedence for FRIP and `--quant`, but peaks are still
    called and written. Samples without any passing nuclear reads get empty
    peak files. Finally, since the quant matrix requires a single shared peak set
    across all samples, combining `--call-peaks` with `--quant` and no `--peaks`
    will skip the quant output (with a warning) while still calling peaks.

**\--peaks-extsize**=*INT*
:   Size of the window each Tn5 insertion site is extended to when building the
    pileup, centred on the insertion (see `--call-peaks` for when it is
    Tn5-shifted). Windows are truncated at the ends of a chromosome, as in
    MACS3. The default value is 150.

**\--peaks-llocal**=*INT*
:   Size of the large local window used to estimate the local Poisson background.
    The default value is 10000. (Note that quaqc follows MACS3's no-control path,
    which uses the genome-wide rate and the llocal window only, omitting the
    smaller slocal term.)

**\--peaks-qval**=*NUM*
:   The q-value (FDR) cutoff for calling a peak. The default value is 0.05, the
    same as `macs3 callpeak`.

**\--peaks-gsize**=*NUM*
:   Effective genome size used for the background rate and the q-value correction.
    By default this is the effective nuclear genome size shown in the quaqc report
    (the summed nuclear chromosome sizes, accounting for
    `--target-list`/`--blacklist`, with organelles excluded). This option can be
    used to override it with a specific value, e.g. a mappable genome size to
    match `macs3 callpeak -g` (scientific notation such as `1.2e8` is accepted).

**\--peaks-min-len**=*INT*
:   Minimum length of a called peak; any shorter peaks are discarded. The default
    is the value of `--peaks-extsize`.

**\--peaks-max-gap**=*INT*
:   Nearby peaks separated by a gap no larger than this value are merged into one.
    The default value is 1, which matches `macs3 callpeak`'s effective merge for
    single-base tag input.

**\--peaks-split**=*FRAC*
:   Once a peak has been called, split it at the valley between two local pileup
    maxima whenever the valley pileup is less than `FRAC` times the lower of the
    two summits (`0 < FRAC < 1`; a typical value is around 0.5). This is off by
    default. To avoid spurious splits, the splitter uses an iterative
    topographic-prominence pass which suppresses shoulder noise, so that only
    genuinely multi-modal peaks end up being subdivided. A peak with N prominent
    subpeaks produces N narrowPeak rows, with each row subject to
    `--peaks-min-len` independently.

**\--peaks-qscore**
:   In addition to the narrowPeak file, write a BGZF-compressed bedGraph of the
    -log10(q-value) signal over the enriched regions
    (`<sample>.qscore.bedGraph.gz`, again Gzip-readable and tabix-indexable). The
    track only contains those positions whose -log10(p-value) is at least
    -log10(`--peaks-qval`), which is the prefilter applied before the q-value
    correction, and whose q-value is below 1; other positions are omitted. As
    the q-value is never smaller than the p-value, the track can include
    q-values that do not pass `--peaks-qval` (typically on the flanks of
    peaks), so threshold the track again if only FDR-passing positions are
    wanted. Note that the Poisson upper tail is evaluated
    in log space whenever the linear-space result would underflow (which happens
    for p-values below ~1e-308, in very strong peaks), so that the track stays
    continuous across the double-precision boundary; individual -log10(q-value)
    values are clamped at 3000 only as a final safety cap.

**\--peaks-dir**=*DIR*
:   As per the `--bedGraph-dir` option, set the output directory for the
    narrowPeak (and qscore) files.

**\--peaks-ext**=*STR*
:   As per the `--keep-ext` option, change the default narrowPeak filename
    extension. Extensions not ending in ".gz" or
    ".bgz" give a plain text file instead.

**\--qscore-ext**=*STR*
:   As per the `--keep-ext` option, change the default qscore bedGraph
    filename extension. Extensions not ending in ".gz" or
    ".bgz" give a plain text file instead.

**\--frags**
:   Read the inputs as fragments files (e.g. `fragments.tsv.gz` from Cell
    Ranger) instead of BAMs: tab-delimited `chrom start end [barcode [count]]`
    lines, 0-based and half-open, sorted by position, and optionally gzipped
    or bgzipped. Lines starting with `#` are skipped, and a `count` above
    2147483647 is an error. Each fragment is treated
    as a properly paired read pair spanning it, giving one insertion at each
    end, with `count - 1` further pairs flagged as duplicates; the barcode is
    stored in the `--sc-tag` tag, so `--sc` and `-r/-R` work as with BAMs. As
    fragment ends are already Tn5-adjusted, no Tn5 shifts are applied, and as
    there are no sequences or MAPQ scores, GC content is not calculated and
    MAPQ shows as missing. "Alignment" sizes are those of the fragments, read
    depth counts each fragment once, and FRiP and `--quant` count insertions.
    Note that Tn5-adjusted fragments are 8-9 bp shorter than the read pairs
    they come from (Cell Ranger uses +4/-5, `--frags-out` +4/-4), which shifts
    the fragment size stats, size classes and `--min-flen`/`--max-flen`
    filtering; use `--frags-tn5` to make these comparable with reports from
    BAMs. Cannot be combined with `--keep`.

**\--frags-tn5**=*FWD,REV*
:   The Tn5 shift the fragments file was made with (4,5 for Cell Ranger, 4,4
    for `--frags-out`), added back to fragment sizes so that they match those
    of the original read pairs. Insertion sites are unaffected. Each shift
    must be between 0 and 1000. The default is 0,0, which uses the fragment
    sizes as written.

**\--chrom-sizes**=*FILE*
:   Sequence names and lengths for `--frags`, from the first two columns of
    FILE (so a FASTA index works too). Fragments on other sequences are
    skipped. Without it, the sequences are those found in each fragments file,
    with lengths taken from their largest fragment end (which slightly
    underestimates the genome size).

**\--sc**
:   Write a per-barcode QC table for single-cell data, grouping reads by the
    cell barcode tag (see `--sc-tag`). This is a Gzipped TSV with one row per
    barcode, sorted by fragment count, with the columns `barcode`, `reads`,
    `passing_filters`, `fragments` (passing nuclear fragments), `duplicates`,
    `mito_fraction`, `plastid_fraction`, `blacklist_fraction` (reads outside
    `--target-list` or inside `--blacklist`), `frip` (requires `--peaks`),
    `tss_enrichment` (requires `--tss`) and `nucleosome_ratio` (mono-nucleosomal
    over nucleosome-free fragments). Unavailable values are written as NA.
    The per-cell TSS enrichment is calculated as in Signac: Tn5 insertions
    (read 5-prime ends, shifted only when `--tss-tn5` is set)
    within 50 bp of a TSS over those in the outermost 100 bp of the
    `--tss-size` window, per base. This differs from the TSS enrichment in the
    report, so the two are not directly comparable. Reads without the tag are
    left out of the table but not the report. Use `--sc-whitelist` to only
    consider certain barcodes.

**\--sc-tag**=*STR*
:   The tag holding the cell barcode. The default is CB.

**\--sc-min-frags**=*INT*
:   Only write barcodes with at least this many passing nuclear fragments.
    The default is 1.

**\--sc-dir**=*DIR*
:   As per the `--keep-dir` option, change the default output directory for
    the barcode tables.

**\--sc-ext**=*STR*
:   As per the `--keep-ext` option, change the default barcode table filename
    extension. The default is .barcodes.tsv.gz. Extensions not ending in ".gz" or
    ".bgz" give a plain text file instead.

**\--sc-whitelist**=*FILE*
:   Only use reads whose `--sc-tag` barcode is listed in FILE (e.g. the
    barcodes called as cells), one per line; anything after a tab, comma or
    space is ignored, so CSV files with the barcode in the first column work
    too. Other reads are left out of the filtered stats, outputs and barcode
    table, as with `-r/-R`, but still count towards the unfiltered stats, and
    are reported separately as reads not in the whitelist (rather than as
    blacklisted, so that the blacklisted fraction keeps its meaning). Reads
    without a barcode are still reported as such with `--sc`. Library complexity is then calculated within each
    barcode, as with `--sc`.
    Barcodes must match exactly, including any "-1" suffix, and a warning is
    given if none of them do. Works with BAMs and `--frags`, and does not
    require `--sc`.

**\--tn5-fwd**=*INT*
:   Set the forward-strand Tn5 offset (default: 4 bp). This value is added
    to the 5-prime coordinate when `--tss-tn5`, `--bedGraph-tn5`,
    `--bed-tn5`, or `--quant-tn5` is enabled. Setting an offset alone does
    not enable shifting.

**\--tn5-rev**=*INT*
:   Set the reverse-strand Tn5 offset (default: 4 bp). This value is subtracted
    from the 5-prime coordinate when `--tss-tn5`, `--bedGraph-tn5`,
    `--bed-tn5`, or `--quant-tn5` is enabled. Setting an offset alone does
    not enable shifting. Use `--tn5-rev 5` to reproduce the +4/-5 default
    used before quaqc 1.7.

**-j** *INT*, **\--threads**=*INT*
:   Set the number of child threads used to process input BAMs. At minimum,
    one child thread is launched (meaning quaqc technically uses two threads,
    though not simultaneously), and at maximum, one child thread per sample
    is launched (in addition to the main parent thread). Any threads requested
    beyond the number of samples are placed in a shared pool used by htslib to
    decompress the input BAMs and to compress the output files (filtered BAMs,
    bedGraphs, BED files and peak files), so even a single sample benefits from
    a higher thread count. All of the data
    structures are duplicated for each new thread, meaning memory usage will
    increase linearly with increasing thread count. When using default settings,
    the `--max-depth` option has the biggest impact on memory growth. Set this
    to a lower value to mitigate this.

**-i** *STR*, **\--title**=*STR*
:   Assign a title to the run. All output reports will contain this title.

**-c**, **\--continue**
:   If set when processing more than one input file, quaqc will keep running if
    it encounters errors processing individual files (e.g. one file is unsorted).

**-v**, **\--verbose**
:   Print progress messages during runtime. This flag can be used a second time
    to further increase verbosity.

**\--version**
:   Print the version number of quaqc to `stdout` and exit.

**-h**, **\--help**
:   Print a help message with a brief description of all available commands.

# BUGS

Please report bugs on GitHub: <https://github.com/bjmt/quaqc/issues>

# AUTHOR

quaqc was created by Benjamin Jean-Marie Tremblay.
