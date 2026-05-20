[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/quaqc/README.html)
# quaqc: *QU*ick *A*TAC-seq *Q*uality *C*ontrol

_Also works with any unspliced DNA-seq experiment! Compatible with plant genomes!!_

## Installation

Requires gcc/clang and GNU Make, tested with macOS and Linux. Basic install:

```sh
git clone https://github.com/bjmt/quaqc  # Or download latest release
cd quaqc
make release-full
make test  # Make sure quaqc produces the expected outputs (optional)
make install  # Copy quaqc + manual to /usr/local (optional, may require sudo)
```

See [INSTALL](./INSTALL) for configuration options.

Alternatively for conda users, grab it from [Bioconda](https://bioconda.github.io/recipes/quaqc/README.html):

```sh
# Example environment setup:
conda create -y --name quaqc -c conda-forge -c bioconda quaqc
```

## Quick start

To see a basic description of all available parameters, run `./quaqc -h`. For
more detailed help, see the [manual page](./doc/quaqc.1.md).

quaqc comes built-in with sensible defaults, meaning few parameters must be
specified for regular usage. (The hardcoded defaults can be changed before
compilation by editing [quaqc.h](src/quaqc.h).) To run quaqc using the test
data:

```sh
./quaqc -v --output-dir . --peaks test/peak.bed --tss test/tss.bed \
    --target-list test/target.bed test/reads.bam
cat ./reads.quaqc.txt
```

This command changes the location of the output QC report to the current directory,
and uses the peak and TSS files to generate additional stats. Since this example
BAM is just a subset of reads contained within a small region of the Arabidopsis
genome, the `target.bed`
file restricts quaqc to only consider that region of the genome (and thus adjust
how it calculates the stats). See a copy of the output
report [here](./test/reads.quaqc.txt). 

Note that quaqc can also save the final reads passing all filters to a new BAM
file via the `-S/--keep` flag. (This will increase the runtime.)

## quaqcr

For those who prefer to analyze their data with R, a companion package
[`quaqcr`](https://github.com/bjmt/quaqcr) is available. This package contains
functions for both executing quaqc from within R as well as analyzing all of
its outputs made available when outputting the results in JSON format. See
the README for a detailed tutorial.

## Help

Please open an [issue](https://github.com/bjmt/quaqc/issues) on GitHub.

## Citation

Please cite the following journal article if you find this software useful
in your research:

Tremblay, B.J.M. and Qüesta, J.I. (2024). quaqc: efficient and quick ATAC-seq quality control and filtering. _Bioinformatics_ **40**, btae649. [https://doi.org/10.1093/bioinformatics/btae649](https://doi.org/10.1093/bioinformatics/btae649)

## Testing

Two test suites are included in `test/`.

**Golden output test** (`make test`): runs quaqc on `test/reads.bam` and diffs the
output against the committed reference report `test/reads.quaqc.txt`. No additional
dependencies are required beyond quaqc itself. When making intentional changes to
the output format or statistics, regenerate the reference by replacing
`reads.quaqc.txt` with the new output.

**Comprehensive test suite** (`bash test/test_suite.sh`): constructs small BAMs
from scratch and verifies specific behaviours, including regression tests for all
known bug fixes. Requires:

- `samtools` (for BAM creation and indexing)
- `python3` (standard library only; for JSON parsing)

## Additional use cases

### Calling peaks directly (no control needed)

quaqc can call peaks itself during a QC run, with no input/control sample, using
a MACS3-style algorithm. Add the `--call-peaks` flag and quaqc writes an ENCODE
narrowPeak file per sample:

```sh
quaqc -v --call-peaks Sample.bam
# -> Sample.narrowPeak.gz
```

A Tn5-insertion pileup is extended by `--peaks-extsize` (default 150 bp), a
local Poisson background is estimated from the genome-wide insertion rate and a
`--peaks-llocal` window (default 10000 bp), and p-values are converted to
genome-wide Benjamini-Hochberg q-values with cutoff `--peaks-qval` (default
0.05, as in `macs3 callpeak`). Add `--peaks-qscore` to also write a −log10(q)
bedGraph track. When `--peaks` is not supplied, the called peaks also drive the
fraction of reads in peaks (FRIP) in the report. Enabling this reads each BAM a
second time; QC runs without `--call-peaks` are unaffected.

The effective genome size used for the background rate and the q-value
correction is, by default, the effective nuclear genome size reported by quaqc
(summed nuclear chromosome sizes, accounting for `--target-list`/`--blacklist`,
organelles excluded); it can be overridden with `--peaks-gsize` (e.g. to a
mappable genome size matching `macs3 callpeak -g`). In a controlled comparison
on a real Arabidopsis ATAC-seq sample — feeding the same quaqc-filtered
insertion set to both tools and giving them the same effective genome size —
the calls agree closely with `macs3 callpeak` at the shared default `q ≤ 0.05`
(base-pair Jaccard ≈ 0.86–0.88, with the large majority of peaks reciprocally
overlapping). quaqc follows MACS3's no-control background (genome-wide rate plus
the large `--peaks-llocal` window). A smaller `--peaks-slocal` window is
available as an optional stringency knob but is off by default, since MACS3's
no-control mode also omits it.

### Creating insertion BED files for use by MACS2/3

A common method for calling ATAC-seq peaks is to provide the reads as a
BED file in order to trick MACS2/3 into using individual reads during pileup
instead of the fragment coordinates in paired-end data. Using the `--bed`
option, this can be done using quaqc, generating identical output as
`bedtools bamtobed`. For example:

```sh
quaqc -0 --bed Sample.bam

macs3 callpeak [...] \
    --treatment Sample.bed.gz --format BED \
    --call-summits --keep-dup all \
    --shift -75 --extsize 150 \
    --nomodel --nolambda
```

However since we only care about the 5-prime ends of each read (i.e. the
insertion sites) when calling peaks this way, we can also add the `--bed-ins`
flag to tell quaqc to only output the 5-prime coordinates of the reads with
no additional BED fields, saving a decent amount of disk space in a way
which will not affect MACS2/3.

### Quantifying reads overlapping peaks from a BED file

After finding peaks, the next step is generally to quantify the number of
reads present within the peaks in each sample. quaqc
offers the ability to do this via the `--quant` option. For example, in
a scenario where the current directory contains several BAM files:

```sh
quaqc -0 --peaks peaks.bed --quant counts.tsv --quant-ins --quant-tn5 *.bam
```

Here, the `--quant` option is used to tell quaqc where to output the counts
to (in TSV format). A couple of additional flags are set: `--quant-ins` tells
quaqc to only consider the Tn5 insertion coordinates for each read when
looking for overlaps instead of the entire read, and `--quant-tn5` will
tell quaqc to adjust the read coordinates to account for the Tn5
transposition offset when looking for overlapping peaks. Since all read
filters are still applied during read counting, this removes the need to
create a second filtered BAM before quantification.

### Creating bedGraph files centered around the 5-prime ends of reads

Typically read pileups of ATAC-seq data (such as bedGraph files) are made
in such a way as to visualize the sites of transposition, which are the
5-prime ends of the reads. This means needing to resize each read before
creating a bedGraph file. Both of these steps can be performed simultaneously
using quaqc:

```sh
quaqc -0 --bedGraph --bedGraph-qlen 150 Sample.bam
```

In this example, a bedGraph file is created where each read is resized
to 150 bp, centered around the 5-prime end of each read. (To use the original read sizes without resizing, simply set `--bedGraph-qlen` to 0.) This functionality can also be used to visualize the exact insertions, adjusting for the Tn5 transposition shift:

```sh
quaqc --bedGraph --bedGraph-tn5 --bedGraph-qlen 1 Sample.bam
```

The Tn5 shift defaults to **+4/-4** as of quaqc 1.7 (previously +4/-5). The
Tn5 dimer leaves a 9-bp staggered cut, and each strand's 5' end sits 4 bp
into the genome from the molecule's centre; +4/-4 is the symmetric, more
accurate convention. The older +4/-5 came from a different interpretation
in which the two strands' cut positions were treated as 9 bp apart rather
than as a single 4-bp-offset cut on each strand. The shift can still be
adjusted to any value via `--tn5-fwd` and `--tn5-rev`.

### Filtering a single-cell ATAC-seq BAM by cell type

Using a set of barcodes, quaqc can subset a BAM by making use of the `--rg-list` and
`--keep` options. For example, using the common `CB` SAM flag typically used for storing
barcodes:

```sh
quaqc -0 -A --rg-list barcodes.txt --rg-tag CB --keep --keep-ext .MyCellType.bam Sample.bam
```

The `-0` flag prevents quaqc from creating a QC report, thus making the output BAM
the only file created by quaqc. The `-A` flag can be used if this BAM has already been
filtered, and no additional filtering is desired.

### Fast iteration of the effects of different read quality thresholds

quaqc is fairly performant, but it can still require some patience for decently
sized BAMs (e.g., about one minute for 80 million reads from Arabidopsis ATAC-seq).
To substantially speed up quaqc to iterate through different filtering
thresholds, make use of the `-n/--target-names` to restrict quaqc to only
look at single chromosomes. This is often enough to get an idea of the quality of
the data while getting a several fold speed up (e.g., restricting quaqc to the
first chromosome of Arabidopsis takes just over 10 seconds for the previously
mentioned example).

For example, to try out several MAPQ thresholds for an Arabidopsis ATAC-seq sample
by only scanning chromosome 1 (which is just '1' for this version of TAIR10):

```sh
for i in 5 10 15 20 25 30 ; do
    quaqc -n 1 -q $i -i "MAPQ >= ${i}" -O .quaqc.mapq${i}.txt Sample.bam
done
```

Now, six different MAPQ thresholds have been tested in the time it would take
to process the entire BAM file once across all chromosomes. (The `-i/--title`
flag is used to add a unique title to each run.)

### Quick motif footprints

The TSS pileup functionality of quaqc can be used to instead generate motif
footprints. Note that these are only useful for testing, as no correction
of base composition is peformed to reduce Tn5 transposase insertion biases. The output
must be saved in JSON format to recover the footprint data, which can then
be plotted with an external program (such as [`quaqcr`](https://github.com/bjmt/quaqcr)).

In this example code, the `--footprint` preset will adjust the TSS pileup
to produce single base resolution data of Tn5 transposase insertion
frequency. The `--nfr` preset is also used to only consider nucleosome-free
reads.

```sh
quaqc --nfr --footprint --tss motif.bed --json sample_motif.json Sample.bam
```

## The metrics

See this [annotated report](doc/metrics.md) for a description of the metrics.

### A note on additional metrics

The set of metrics output by quaqc are those that I personally have
found useful. If you can think of additional important ones,
please create an issue on GitHub and I would be happy to implement
them if it seems feasible to do so.

## Extra

### A note on the default Tn5 shift values (+4/-5)

It is standard practice to adjust the start coordinates of ATAC-seq
fragments to account for the ~9 bp footprint of the Tn5 transposase by
adding 4 bp to the start and substracting 5 bp from the end (+4/-5).
However, some articles such as [this one](https://www.biorxiv.org/content/10.1101/2024.12.25.630221v2.full)
instead suggest +4/-4 might better capture the true Tn5 offset and allow
for better estimation of the sequence composition bias of transposition.
To use this alternative offset in quaqc, simply add `--tn5-rev 4`.

### Information on input BAMs

quaqc is meant to work with unfiltered BAMs produced by sequence
alignment tools such as `bowtie2`. However, some processing
steps are recommended and/or required. These include:

- `samtools fixmate` so that quaqc can compute accurate
  mate and fragment size metrics for PE experiments (optional,
  though not having proper read mate data may require using
  the `--use-nomate` flag to stop quaqc from filtering all PE reads)
- `samtools sort` if the reads are not already
  coordinate sorted (required)
- `samtools markdup` (or an equivalent command) so that
  quaqc can compute read duplication metrics (optional)
- `samtools index` to generate an accompanying index file
  (optional; quaqc will create one if missing)

My personal recommendation is to run all of these commands simultaneously
during sequence alignment. For example:

```sh
[bowtie2/etc ... ] \
  | samtools fixmate -m -u - - \
  | samtools sort -u - \
  | samtools markdup --write-index - file.bam
```

This requires a sequence aligner which can output its results to `stdout`,
as well as being grouped by read name. For further information check out
[this article](http://www.htslib.org/algorithms/duplicate.html).

quaqc only works with indexed BAMs, though actually indexing them before
using quaqc is optional. If no index can be found then quaqc will
attempt to create the index.

### CRAM

As far as I can tell CRAM files work fine as well, as long as the reference
is available locally. See the notes in the installation instructions
about compiling quaqc with libcurl if you need to work with CRAMs depending
on remote references. The Bioconda version is dynamically linked to the full version of HTSlib, making it fully compatible with any type of CRAM.

### Long reads

Some quick testing shows that quaqc seems to work with DNA-seq long read
BAMs too. However if you try it out and see obvious errors in the output,
please open an issue and I will do my best to fix the problem. Overall
this is probably the wrong tool to use to run QC on long reads. Keep in
mind quaqc will not properly handle supplementary alignments.

### Spliced reads

I have not tested quaqc with BAMs containing spliced reads (e.g. RNA-seq),
but I expect most of the statistics (such as alignment and fragment lengths)
would be incorrectly calculated. Even the number of reads may be wrongly
counted, since quaqc is not set up to properly handle supplementary alignments.

