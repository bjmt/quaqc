#!/bin/bash

echo "Running test of quaqc output."

if ! ../quaqc --output-ext .test.txt -P peak.bed -T tss.bed -t target.bed reads.bam ; then
  echo "Test failed, quaqc encountered an error."
  exit 1
fi

set -e
diff <(awk 'NR>11' reads.quaqc.txt) <(awk 'NR>11' reads.test.txt) > diff.txt

if [ -s diff.txt ] ; then
  echo "Test failed, found the following diff:"
  cat diff.txt
  exit 1
fi
echo "Test succeeded, no changes in output."
rm -f reads.test.txt
rm -f diff.txt

# --- Peak calling regression -----------------------------------------------------
# Pinned parameters keep this deterministic across environments. Only the peak
# coordinates (cols 1-4) are compared, so the check does not depend on exact
# floating-point score formatting.

echo "Running test of quaqc peak calling."

if ! ../quaqc --call-peaks --peaks-extsize 150 --peaks-qval 0.05 --peaks-max-gap 50 \
    --output-ext .pktest.txt reads.bam ; then
  echo "Peak test failed, quaqc encountered an error."
  exit 1
fi

gzip -dc reads.narrowPeak.gz | cut -f1-4 > reads.narrowPeak.test
diff reads.narrowPeak.ref reads.narrowPeak.test > peak.diff.txt

if [ -s peak.diff.txt ] ; then
  echo "Peak test failed, found the following diff:"
  cat peak.diff.txt
  exit 1
else
  echo "Peak test succeeded, no changes in output."
  rm -f reads.pktest.txt reads.narrowPeak.gz reads.narrowPeak.test peak.diff.txt
  exit 0
fi
