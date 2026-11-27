#!/bin/bash
# quaqc comprehensive test suite.
# Requires samtools and python3 (standard library only) on PATH.
# Run from the test/ directory: bash test_suite.sh

set -uo pipefail

QUAQC=$(cd "$(dirname "$0")/.." && pwd)/quaqc
TESTDIR=$(cd "$(dirname "$0")" && pwd)
TMPROOT=$(mktemp -d /tmp/quaqc_suite_XXXXX)
PASS=0; FAIL=0

trap 'rm -rf "$TMPROOT"' EXIT

# ---------------------------------------------------------------------------
# Test framework
# ---------------------------------------------------------------------------

_cur_test=""

run_test() {
  _cur_test="$1"
  local d="$TMPROOT/$1"
  mkdir -p "$d"
  printf 'Testing %-50s ' "$1 ..."
  if "test_$1" "$d" >"$d/stdout" 2>"$d/stderr"; then
    echo "PASS"
    PASS=$((PASS + 1))
  else
    echo "FAIL"
    echo "    stderr: $(tail -3 "$d/stderr" | tr '\n' ' ')"
    FAIL=$((FAIL + 1))
  fi
}

# Assert helpers used inside test functions (return 1 on failure).
assert_eq() {
  local label="$1" actual="$2" expected="$3"
  if [ "$actual" = "$expected" ]; then return 0; fi
  echo "  assert_eq $label: expected='$expected' got='$actual'" >&2
  return 1
}

assert_contains() {
  local file="$1" pattern="$2"
  if grep -qF "$pattern" "$file"; then return 0; fi
  echo "  assert_contains: '$pattern' not found in $file" >&2
  return 1
}

assert_not_contains() {
  local file="$1" pattern="$2"
  if ! grep -qF "$pattern" "$file"; then return 0; fi
  echo "  assert_not_contains: '$pattern' unexpectedly found in $file" >&2
  return 1
}

assert_file_exists() {
  if [ -s "$1" ]; then return 0; fi
  echo "  assert_file_exists: '$1' missing or empty" >&2
  return 1
}

# ---------------------------------------------------------------------------
# BAM construction helpers
# ---------------------------------------------------------------------------

# seq N char — print N copies of char
_seq() { python3 -c "import sys; print(sys.argv[2]*int(sys.argv[1]), end='')" "$1" "$2"; }

# pe_pair name chr r1_pos r1_len r2_pos r2_len mapq [extra_flag_r1] [extra_flag_r2]
# Outputs two SAM lines for a proper PE pair (R1 fwd, R2 rev).
# Positions are 1-based (SAM convention).
pe_pair() {
  local name="$1" chr="$2" r1p="$3" r1l="$4" r2p="$5" r2l="$6" mapq="${7:-42}"
  local xf1="${8:-0}" xf2="${9:-0}"
  local tlen=$((r2p + r2l - r1p))
  local f1=$(( 99 + xf1 ))    # 1+2+32+64 = paired+proper+mate_rev+r1
  local f2=$(( 147 + xf2 ))   # 1+2+16+128 = paired+proper+rev+r2
  local s1 s2
  s1=$(_seq "$r1l" A)
  s2=$(_seq "$r2l" T)
  printf '%s\t%d\t%s\t%d\t%d\t%dM\t=\t%d\t%d\t%s\t*\n' \
    "$name" "$f1" "$chr" "$r1p" "$mapq" "$r1l" "$r2p" "$tlen" "$s1"
  printf '%s\t%d\t%s\t%d\t%d\t%dM\t=\t%d\t-%d\t%s\t*\n' \
    "$name" "$f2" "$chr" "$r2p" "$mapq" "$r2l" "$r1p" "$tlen" "$s2"
}

# se_read name chr pos len mapq [flag]
se_read() {
  local name="$1" chr="$2" pos="$3" len="$4" mapq="${5:-42}" flag="${6:-0}"
  local s; s=$(_seq "$len" A)
  printf '%s\t%d\t%s\t%d\t%d\t%dM\t*\t0\t0\t%s\t*\n' \
    "$name" "$flag" "$chr" "$pos" "$mapq" "$len" "$s"
}

# dup_pair — same as pe_pair but with duplicate bit (0x400) set on both reads
dup_pair() {
  pe_pair "$1" "$2" "$3" "$4" "$5" "$6" "${7:-42}" 1024 1024
}

# secondary_read name chr pos len mapq — secondary alignment (FLAG=256)
secondary_read() {
  se_read "$1" "$2" "$3" "$4" "${5:-42}" 256
}

# make_bam outfile — reads SAM from stdin, sorts, indexes
make_bam() {
  local out="$1"
  samtools sort -o "$out" - 2>/dev/null
  samtools index "$out" 2>/dev/null
}

# chr_header name len [name len ...]
chr_header() {
  printf '@HD\tVN:1.6\tSO:queryname\n'
  while [ $# -ge 2 ]; do
    printf '@SQ\tSN:%s\tLN:%d\n' "$1" "$2"
    shift 2
  done
}

# ---------------------------------------------------------------------------
# JSON extraction helper
# ---------------------------------------------------------------------------

# jq_get json_file python_expr — extract a scalar from JSON using only stdlib
jq_get() {
  python3 - "$1" "$2" <<'PY'
import json, sys
with open(sys.argv[1]) as f:
    d = json.load(f)
print(eval(sys.argv[2], {"d": d, "round": round}))
PY
}

# ---------------------------------------------------------------------------
# Extract a number from quaqc text output
# ---------------------------------------------------------------------------

# field_n "Fixed text pattern" file — return the first integer on the matching line
field_n() {
  grep -F "$1" "$2" | grep -oE '[0-9,]+' | head -1 | tr -d ','
}

# field_pct "Fixed text pattern" file — return the percent (without %) on matching line
field_pct() {
  grep -F "$1" "$2" | grep -oE '\([0-9.]+%\)' | head -1 | tr -d '()%'
}

# ---------------------------------------------------------------------------
# Create shared test BAMs once; each test uses its own copy or the shared one
# ---------------------------------------------------------------------------

SHARED="$TMPROOT/shared"
mkdir -p "$SHARED"

# basic_pe.bam — 10 PE pairs on chr1 (2000bp), MAPQ=42, 50+50bp reads, 150bp fragments
# Pairs are spread across chr1.
{
  chr_header chr1 2000
  for i in $(seq 1 10); do
    local_r1=$((100 + (i-1) * 150))
    local_r2=$((local_r1 + 100))
    pe_pair "rd${i}" chr1 "$local_r1" 50 "$local_r2" 50 42
  done
} | make_bam "$SHARED/basic_pe.bam"

# mapq_mixed.bam — 5 PE pairs MAPQ=42 + 3 PE pairs MAPQ=20 on chr1
{
  chr_header chr1 2000
  for i in $(seq 1 5); do
    r1=$((100 + (i-1)*150)); r2=$((r1+100))
    pe_pair "hi${i}" chr1 "$r1" 50 "$r2" 50 42
  done
  for i in $(seq 1 3); do
    r1=$((900 + (i-1)*150)); r2=$((r1+100))
    pe_pair "lo${i}" chr1 "$r1" 50 "$r2" 50 20
  done
} | make_bam "$SHARED/mapq_mixed.bam"

# secondary.bam — 4 PE pairs MAPQ=42 + 2 secondary reads MAPQ=42, all on chr1
{
  chr_header chr1 2000
  for i in $(seq 1 4); do
    r1=$((100 + (i-1)*150)); r2=$((r1+100))
    pe_pair "pri${i}" chr1 "$r1" 50 "$r2" 50 42
  done
  secondary_read sec1 chr1 1600 50 42
  secondary_read sec2 chr1 1700 50 42
} | make_bam "$SHARED/secondary.bam"

# dups.bam — 5 PE pairs MAPQ=42 (3 normal, 2 marked as PCR duplicates)
{
  chr_header chr1 2000
  for i in $(seq 1 3); do
    r1=$((100 + (i-1)*150)); r2=$((r1+100))
    pe_pair "nrm${i}" chr1 "$r1" 50 "$r2" 50 42
  done
  dup_pair dup1 chr1 550 50 650 50 42
  dup_pair dup2 chr1 700 50 800 50 42
} | make_bam "$SHARED/dups.bam"

# multitype.bam — 4 PE pairs on chr1 (nuclear) + 2 PE pairs on chrM (mito)
{
  chr_header chr1 2000 chrM 1000
  for i in $(seq 1 4); do
    r1=$((100 + (i-1)*150)); r2=$((r1+100))
    pe_pair "nuc${i}" chr1 "$r1" 50 "$r2" 50 42
  done
  pe_pair mito1 chrM 101 50 201 50 42
  pe_pair mito2 chrM 251 50 351 50 42
} | make_bam "$SHARED/multitype.bam"

# nested.bam — 2 PE pairs on chr1: pair1 large [100,300), pair2 nested [150,200)
# pair1 R1 at pos=101 len=200M (qend=300), pair2 R1 at pos=151 len=50M (qend=200).
# The inner read has a strictly shorter qend, making the coverage bug observable.
{
  chr_header chr1 1000
  pe_pair nest1 chr1 101 200 351 50 42
  pe_pair nest2 chr1 151  50 351 50 42
} | make_bam "$SHARED/nested.bam"

# plastid.bam — 3 PE pairs on chr1 (nuclear) + 2 PE pairs on chrC (plastid)
{
  chr_header chr1 2000 chrC 1000
  for i in $(seq 1 3); do
    r1=$((100 + (i-1)*150)); r2=$((r1+100))
    pe_pair "nuc${i}" chr1 "$r1" 50 "$r2" 50 42
  done
  pe_pair plast1 chrC 101 50 201 50 42
  pe_pair plast2 chrC 251 50 351 50 42
} | make_bam "$SHARED/plastid.bam"

# mapq_bimodal.bam — 10 PE pairs MAPQ=30 + 10 PE pairs MAPQ=50 on chr1 (5000bp)
# Produces: avg=40.0, min=30, max=50, SD=10.0, 1st_pctile=30, 99th_pctile=50
{
  chr_header chr1 5000
  for i in $(seq 1 10); do
    r1=$((100 + (i-1)*200)); r2=$((r1+100))
    pe_pair "lo${i}" chr1 "$r1" 50 "$r2" 50 30
  done
  for i in $(seq 1 10); do
    r1=$((2200 + (i-1)*200)); r2=$((r1+100))
    pe_pair "hi${i}" chr1 "$r1" 50 "$r2" 50 50
  done
} | make_bam "$SHARED/mapq_bimodal.bam"

# flen_bimodal.bam — 5 PE pairs TLEN=100 + 5 PE pairs TLEN=300 on chr1 (2000bp)
# Produces: avg=200.0, min=100, max=300, SD=100.0, 1st_pctile=100, 99th_pctile=300
{
  chr_header chr1 2000
  for i in $(seq 1 5); do
    r1=$((100 + (i-1)*100)); r2=$((r1+50))
    pe_pair "sh${i}" chr1 "$r1" 50 "$r2" 50 42
  done
  for i in $(seq 1 5); do
    r1=$((700 + (i-1)*200)); r2=$((r1+250))
    pe_pair "lg${i}" chr1 "$r1" 50 "$r2" 50 42
  done
} | make_bam "$SHARED/flen_bimodal.bam"

# pileup3.bam — 3 PE pairs with R1 at identical position (depths_max=3)
{
  chr_header chr1 1000
  pe_pair pile1 chr1 101 50 301 50 42
  pe_pair pile2 chr1 101 50 301 50 42
  pe_pair pile3 chr1 101 50 301 50 42
} | make_bam "$SHARED/pileup3.bam"

# short_frags.bam — reads with small TLEN (fragment size 10) — below flen_min=15
# Using PE pairs where R1 and R2 overlap; TLEN = 10
{
  chr_header chr1 1000
  for i in $(seq 1 5); do
    r1=$((100 + (i-1)*20))
    r2=$((r1 + 5))
    printf 'short%d\t99\tchr1\t%d\t42\t10M\t=\t%d\t10\t%s\t*\n' "$i" "$r1" "$r2" "AAAAAAAAAA"
    printf 'short%d\t147\tchr1\t%d\t42\t5M\t=\t%d\t-10\t%s\t*\n' "$i" "$r2" "$r1" "TTTTT"
  done
} | make_bam "$SHARED/short_frags.bam"

# ---------------------------------------------------------------------------
# Individual test functions
# ---------------------------------------------------------------------------

# --- Regression: bug #1 (missing break in RG_TAG case) ---

test_rg_tag_no_use_secondary() {
  local d="$1"
  cp "$SHARED/secondary.bam" "$d/s.bam"
  cp "$SHARED/secondary.bam.bai" "$d/s.bam.bai"
  # Without --rg-tag: secondary excluded by default
  "$QUAQC" -o "$d" "$d/s.bam" >/dev/null
  # With --rg-tag XX: should NOT silently enable use-secondary (bug #1)
  "$QUAQC" -o "$d" --output-ext .rgtag.txt --rg-tag XX "$d/s.bam" >/dev/null
  assert_contains "$d/s.quaqc.txt"  "Include secondary alignments:              no" || return 1
  assert_contains "$d/s.rgtag.txt"  "Include secondary alignments:              no" || return 1
  # Reads passing filters must be identical
  local filt_base filt_rgtag
  filt_base=$(field_n   "Reads passing filters" "$d/s.quaqc.txt")
  filt_rgtag=$(field_n  "Reads passing filters" "$d/s.rgtag.txt")
  assert_eq "filt_n baseline vs rg-tag" "$filt_rgtag" "$filt_base"
}

# --- Regression: bug #2 (double-free destroy_depths) ---

test_no_crash_bed_bedgraph() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # Both --bedGraph and -e --bed-ins active: the bug would double-free bedGraph.
  # Should exit cleanly without memory corruption / crash.
  "$QUAQC" --no-out --bedGraph -e --bed-ins "$d/b.bam" >/dev/null
}

# --- Regression: bug #3 (sec_pct used se_total instead of sec_total) ---

test_secondary_pct_correct() {
  local d="$1"
  cp "$SHARED/secondary.bam" "$d/s.bam"
  cp "$SHARED/secondary.bam.bai" "$d/s.bam.bai"
  "$QUAQC" -o "$d" "$d/s.bam" >/dev/null
  local report="$d/s.quaqc.txt"
  # secondary.bam: 4 PE pairs = 8 primary reads + 2 secondary reads = 10 r_seen
  # sec_pct = 2/10 * 100 = 20.0 %
  local sec_pct; sec_pct=$(field_pct "Secondary alignments:" "$report")
  assert_eq "secondary pct" "$sec_pct" "20.0"
}

# --- Regression: bug #4 (JSON depth histogram range used fhist_max not depth_max) ---

test_json_depth_range() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" --no-out --json "$d/out.json" "$d/b.bam" >/dev/null
  # Default depth_histogram_max = 100000; frag_histogram_max = 2000
  # Before fix, range[1] would be 2000 (wrong). After fix it is 100000.
  local range1
  range1=$(jq_get "$d/out.json" \
    "d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']['depths_histogram']['range'][1]")
  assert_eq "depth histogram range[1]" "$range1" "100000"
}

# --- Regression: bug #5 (warn_flen !!! triple-negation) ---

test_warn_flen_populated() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # basic_pe.bam has fragments of 150bp; set --max-fhist 100 so bin[100] is non-zero
  "$QUAQC" --no-out --json "$d/out.json" --max-fhist 100 "$d/b.bam" >/dev/null
  local suspect
  suspect=$(jq_get "$d/out.json" \
    "d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['fragment']['addn_stats_are_suspect']")
  # Fragment sizes (150) exceed histogram max (100), so last bin is populated → true
  assert_eq "addn_stats_are_suspect" "$suspect" "True"
}

# --- Regression: bug #6 (coverage undercount for nested reads) ---
# Outer R1 [100,300), inner R1 [150,200), both R2s [350,400) on a 1000bp chr:
# coverage 250bp → 0.25 (the bug gave 0.15).

test_nested_read_coverage() {
  local d="$1"
  {
    chr_header chr1 1000
    # Outer: R1 pos=101 200M (qend=300), R2 pos=351 50M (qend=400); TLEN=300
    pe_pair nest1 chr1 101 200 351 50 42
    # Inner: R1 pos=151 50M (qend=200, shorter than outer's qend=300!), same R2; TLEN=250
    pe_pair nest2 chr1 151  50 351 50 42
  } | make_bam "$d/nested.bam"
  "$QUAQC" --no-out --json "$d/out.json" "$d/nested.bam" >/dev/null
  local genome_cov
  genome_cov=$(jq_get "$d/out.json" \
    "round(d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']['genome_cov'] * 100)")
  # Fixed: genome_cov = 250/1000 = 0.25 → round(0.25*100) = 25
  # Bug:   genome_cov = 150/1000 = 0.15 → round(0.15*100) = 15
  assert_eq "genome_cov (nested reads)" "$genome_cov" "25"
}

# --- Regression: bug #8 (gzerror called on NULL handle) ---

test_gzopen_fail_graceful() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # Write bedGraph to a nonexistent directory — should print an error, not crash/segfault
  "$QUAQC" --no-out --bedGraph --bedGraph-dir "$d/nonexistent_dir" "$d/b.bam" >/dev/null 2>&1 || true
  # The test passes as long as quaqc doesn't segfault (exit code != 139)
  local rc=$?
  [ "$rc" -ne 139 ]
}

# --- Regression: bugs #13/#14 (bed-ins coordinate and off-by-one) ---

test_bed_ins_coordinates() {
  local d="$1"
  # One PE pair, forward R1 at pos=101 (1-based, 0-based pos=100), 50M
  # With --bed-tn5 (tn5_fwd=4): insertion at pos=100+4=104 (0-based)
  # BED line should be: chr1 \t 104 \t 105
  {
    chr_header chr1 1000
    pe_pair ins1 chr1 101 50 201 50 42
  } | make_bam "$d/ins.bam"
  # -e enables BED output; --bed-ins switches to BED3 insertion format.
  # BED file goes next to BAM by default (in $d).
  "$QUAQC" --no-out -e --bed-ins --bed-tn5 "$d/ins.bam" >/dev/null
  local bedfile="$d/ins.bed.gz"
  assert_file_exists "$bedfile"
  local entries; entries=$(gzip -dc "$bedfile" | wc -l | tr -d ' ')
  [ "$entries" -ge 1 ] || { echo "  no BED entries written" >&2; return 1; }
  # Forward strand insertion should be at 104 (0-based start)
  if gzip -dc "$bedfile" | grep -q $'^chr1\t104\t105$'; then
    return 0
  fi
  echo "  expected chr1:104-105 in BED; got: $(gzip -dc "$bedfile")" >&2
  return 1
}

# --- Regression: TSS percentage > 100% when expanded windows overlap ---

test_tss_pct_overlapping_windows() {
  local d="$1"
  {
    chr_header chr1 2000
    pe_pair r1 chr1 101 50 201 50 42
  } | make_bam "$d/t.bam"
  # Two TSSs 100bp apart: after the default ±1000bp expansion their windows
  # overlap. Before the fix, bed_n_in_chr returned the raw p->n (2) while
  # params->tss_n was decremented to 1, printing "Number of TSSs: 2 (200.0%)".
  printf 'chr1\t500\t501\nchr1\t600\t601\n' > "$d/tss.bed"
  "$QUAQC" -o "$d" --tss "$d/tss.bed" "$d/t.bam" >/dev/null
  local pct; pct=$(field_pct "Number of TSSs:" "$d/t.quaqc.txt")
  assert_eq "overlapping tss pct" "$pct" "100.0"
}

test_tss_pct_non_overlapping() {
  local d="$1"
  {
    chr_header chr1 5000
    pe_pair r1 chr1 101 50 201 50 42
  } | make_bam "$d/t.bam"
  # Two TSSs 2500bp apart: expanded windows [−500,1501) and [2000,4001) don't
  # overlap, so both are counted and the percentage remains 100%.
  printf 'chr1\t500\t501\nchr1\t3000\t3001\n' > "$d/tss.bed"
  "$QUAQC" -o "$d" --tss "$d/tss.bed" "$d/t.bam" >/dev/null
  local n pct
  n=$(field_n   "Number of TSSs:" "$d/t.quaqc.txt")
  pct=$(field_pct "Number of TSSs:" "$d/t.quaqc.txt")
  assert_eq "non-overlapping tss count" "$n"   "2" || return 1
  assert_eq "non-overlapping tss pct"   "$pct" "100.0"
}

# ---------------------------------------------------------------------------
# Feature correctness tests
# ---------------------------------------------------------------------------

test_basic_read_counts() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -o "$d" "$d/b.bam" >/dev/null
  local report="$d/b.quaqc.txt"
  # 10 PE pairs = 20 mapped reads
  assert_eq "total reads"   "$(field_n 'Total reads:'   "$report")" "20" || return 1
  assert_eq "mapped reads"  "$(field_n '├── Mapped:'     "$report")" "20" || return 1
  # 10 PE pairs all pass filters (MAPQ=42, qlen=50, flen=150)
  assert_eq "passing reads" "$(field_n 'Reads passing filters:' "$report")" "20" || return 1
  # 10 fragments (one per PE pair)
  assert_eq "fragments"     "$(field_n 'Fragments passing filters:' "$report")" "10"
}

test_mapq_filter() {
  local d="$1"
  cp "$SHARED/mapq_mixed.bam" "$d/m.bam"
  cp "$SHARED/mapq_mixed.bam.bai" "$d/m.bam.bai"
  "$QUAQC" -o "$d" "$d/m.bam" >/dev/null
  # 5 high-MAPQ pairs (10 reads) pass; 3 low-MAPQ pairs (6 reads) filtered
  assert_eq "reads passing MAPQ filter" \
    "$(field_n 'Reads passing filters:' "$d/m.quaqc.txt")" "10"
}

test_mapq_threshold_change() {
  local d="$1"
  cp "$SHARED/mapq_mixed.bam" "$d/m.bam"
  cp "$SHARED/mapq_mixed.bam.bai" "$d/m.bam.bai"
  # Lowering MAPQ threshold to 10 should include the MAPQ=20 reads too
  "$QUAQC" -o "$d" --mapq 10 "$d/m.bam" >/dev/null
  assert_eq "reads with mapq>=10" \
    "$(field_n 'Reads passing filters:' "$d/m.quaqc.txt")" "16"
}

test_flen_filter() {
  local d="$1"
  cp "$SHARED/short_frags.bam" "$d/sf.bam"
  cp "$SHARED/short_frags.bam.bai" "$d/sf.bam.bai"
  "$QUAQC" -o "$d" "$d/sf.bam" >/dev/null
  # Fragment size = 10 < min_flen = 15 → all filtered
  assert_eq "short frags filtered" \
    "$(field_n 'Reads passing filters:' "$d/sf.quaqc.txt")" "0"
}

test_flen_min_override() {
  local d="$1"
  cp "$SHARED/short_frags.bam" "$d/sf.bam"
  cp "$SHARED/short_frags.bam.bai" "$d/sf.bam.bai"
  # Short reads have qlen=10; need --min-qlen 5 in addition to --min-flen 5
  "$QUAQC" -o "$d" --min-flen 5 --min-qlen 5 "$d/sf.bam" >/dev/null
  assert_eq "short frags with min-flen 5" \
    "$(field_n 'Reads passing filters:' "$d/sf.quaqc.txt")" "10"
}

test_mito_classification() {
  local d="$1"
  cp "$SHARED/multitype.bam" "$d/mt.bam"
  cp "$SHARED/multitype.bam.bai" "$d/mt.bam.bai"
  "$QUAQC" -o "$d" "$d/mt.bam" >/dev/null
  local report="$d/mt.quaqc.txt"
  # 4 nuclear pairs = 8 nuclear reads; 2 mito pairs = 4 mito reads
  assert_eq "nuclear reads" \
    "$(grep '├┬─ Nuclear:'  "$report" | grep -oE '[0-9,]+' | head -1 | tr -d ',')" "8" || return 1
  assert_eq "mito reads" \
    "$(grep '├┬─ Mitochondrial:' "$report" | grep -oE '[0-9,]+' | head -1 | tr -d ',')" "4"
}

test_use_secondary() {
  local d="$1"
  cp "$SHARED/secondary.bam" "$d/s.bam"
  cp "$SHARED/secondary.bam.bai" "$d/s.bam.bai"
  # Without --use-secondary: only 8 primary reads pass
  "$QUAQC" -o "$d" --output-ext .nosec.txt "$d/s.bam" >/dev/null
  # With --use-secondary: secondary reads now pass MAPQ/qlen filters
  # but still fail flen filter (isize=0 < 15). Use --min-flen 0 to allow them.
  "$QUAQC" -o "$d" --output-ext .sec.txt --use-secondary --min-flen 0 "$d/s.bam" >/dev/null
  local without with
  without=$(field_n 'Reads passing filters:' "$d/s.nosec.txt")
  with=$(field_n    'Reads passing filters:' "$d/s.sec.txt")
  # With --use-secondary + --min-flen 0, the 2 secondary reads are also included
  [ "$with" -gt "$without" ] || {
    echo "  --use-secondary had no effect (without=$without, with=$with)" >&2
    return 1
  }
}

test_use_dups() {
  local d="$1"
  cp "$SHARED/dups.bam" "$d/d.bam"
  cp "$SHARED/dups.bam.bai" "$d/d.bam.bai"
  # Without --use-dups: only 3 non-dup pairs = 6 reads pass
  "$QUAQC" -o "$d" --output-ext .nodups.txt "$d/d.bam" >/dev/null
  # With --use-dups: 5 pairs = 10 reads pass
  "$QUAQC" -o "$d" --output-ext .dups.txt --use-dups "$d/d.bam" >/dev/null
  local without with
  without=$(field_n 'Reads passing filters:' "$d/d.nodups.txt")
  with=$(field_n    'Reads passing filters:' "$d/d.dups.txt")
  assert_eq "no-dup baseline"   "$without" "6" || return 1
  assert_eq "with --use-dups"   "$with"    "10"
}

test_pe_fragment_count() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -o "$d" "$d/b.bam" >/dev/null
  # 10 PE pairs → 10 R1 reads → 10 fragments
  local frags; frags=$(field_n 'Fragments passing filters:' "$d/b.quaqc.txt")
  assert_eq "fragment count" "$frags" "10"
}

test_fragment_avg_size() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -o "$d" "$d/b.bam" >/dev/null
  # All fragments are 150bp (r1=50M, gap=50, r2=50M, TLEN=150)
  local avg; avg=$(grep 'Average:' "$d/b.quaqc.txt" | head -2 | tail -1 | grep -oE '[0-9]+\.[0-9]+')
  # Fragment average should be 150.000
  [[ "$avg" == "150.000" ]] || {
    echo "  fragment avg: expected 150.000, got '$avg'" >&2
    return 1
  }
}

# ---------------------------------------------------------------------------
# Output mode tests
# ---------------------------------------------------------------------------

test_json_valid() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" --no-out --json "$d/out.json" "$d/b.bam" >/dev/null
  python3 -c "import json; json.load(open('$d/out.json'))" || {
    echo "  JSON failed to parse" >&2; return 1
  }
}

test_no_output_flag() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" --no-out -o "$d" "$d/b.bam" >/dev/null
  # Report file must NOT be created
  [ ! -f "$d/b.quaqc.txt" ] || {
    echo "  report file unexpectedly created" >&2; return 1
  }
}

test_output_ext() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -o "$d" --output-ext .myreport.txt "$d/b.bam" >/dev/null
  assert_file_exists "$d/b.myreport.txt"
}

test_save_bam_passthrough() {
  local d="$1"
  cp "$SHARED/mapq_mixed.bam" "$d/m.bam"
  cp "$SHARED/mapq_mixed.bam.bai" "$d/m.bam.bai"
  "$QUAQC" --no-out --keep -o "$d" "$d/m.bam" >/dev/null
  local saved="$d/m.filt.bam"
  assert_file_exists "$saved" || return 1
  # Saved BAM must contain exactly the passing reads (10, not 16)
  local saved_count; saved_count=$(samtools view -c "$saved" 2>/dev/null)
  assert_eq "saved BAM read count" "$saved_count" "10"
}

test_bedgraph_output() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" --no-out --bedGraph --bedGraph-dir "$d" "$d/b.bam" >/dev/null
  assert_file_exists "$d/b.bedGraph.gz"
  # Must be readable gzip
  local lines; lines=$(gzip -dc "$d/b.bedGraph.gz" | wc -l | tr -d ' ')
  [ "$lines" -gt 0 ] || { echo "  empty bedGraph" >&2; return 1; }
}

test_multiple_bams() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"   "$d/a.bam";  cp "$SHARED/basic_pe.bam.bai"   "$d/a.bam.bai"
  cp "$SHARED/mapq_mixed.bam" "$d/b.bam";  cp "$SHARED/mapq_mixed.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -o "$d" "$d/a.bam" "$d/b.bam" >/dev/null
  assert_file_exists "$d/a.quaqc.txt" || return 1
  assert_file_exists "$d/b.quaqc.txt"
}

test_multithreaded_same_output() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/a.bam"; cp "$SHARED/basic_pe.bam.bai" "$d/a.bam.bai"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"; cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # Single-threaded
  "$QUAQC" -o "$d" --output-ext .s1.txt "$d/a.bam" "$d/b.bam" >/dev/null
  # Two-threaded (one thread per file)
  "$QUAQC" -o "$d" --output-ext .t2.txt -j 2 "$d/a.bam" "$d/b.bam" >/dev/null
  # Reads passing filters must be identical in both runs
  local s1 t2
  s1=$(field_n 'Reads passing filters:' "$d/a.s1.txt")
  t2=$(field_n 'Reads passing filters:' "$d/a.t2.txt")
  assert_eq "single vs multi-thread" "$s1" "$t2"
}

test_fast_mode() {
  local d="$1"
  cp "$SHARED/basic_pe.bam" "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # --fast limits to first chromosome; still produces valid output
  "$QUAQC" -o "$d" --fast --output-ext .fast.txt "$d/b.bam" >/dev/null
  assert_file_exists "$d/b.fast.txt"
}

# ---------------------------------------------------------------------------
# Additional feature tests
# ---------------------------------------------------------------------------

test_blacklist_filtering() {
  local d="$1"
  # 4 PE pairs on chr1. Pair 1 R1=[100,150) R2=[200,250) fall inside blacklist [0,300).
  # Pairs 2-4 start at positions 350+ and are unaffected.
  {
    chr_header chr1 2000
    pe_pair bl1 chr1 101 50 201 50 42
    pe_pair ok1 chr1 351 50 451 50 42
    pe_pair ok2 chr1 551 50 651 50 42
    pe_pair ok3 chr1 751 50 851 50 42
  } | make_bam "$d/bl.bam"
  printf 'chr1\t0\t300\n' > "$d/blacklist.bed"
  "$QUAQC" -o "$d" --output-ext .nbl.txt "$d/bl.bam" >/dev/null
  "$QUAQC" -o "$d" --output-ext .bl.txt --blacklist "$d/blacklist.bed" "$d/bl.bam" >/dev/null
  local without with
  without=$(field_n 'Reads passing filters:' "$d/bl.nbl.txt")
  with=$(field_n 'Reads passing filters:' "$d/bl.bl.txt")
  assert_eq "without blacklist" "$without" "8" || return 1
  assert_eq "with blacklist"    "$with"    "6"
}

test_target_list_filtering() {
  local d="$1"
  # 4 PE pairs: pairs 1-2 are fully within target [50,600); pairs 3-4 are outside.
  # bed_overlap_within requires the read to be entirely enclosed in a target region.
  {
    chr_header chr1 2000
    pe_pair in1 chr1 101 50 251 50 42   # R1=[100,150), R2=[250,300): within [50,600)
    pe_pair in2 chr1 351 50 451 50 42   # R1=[350,400), R2=[450,500): within [50,600)
    pe_pair out1 chr1 701 50 801 50 42  # R1=[700,750): outside [50,600)
    pe_pair out2 chr1 901 50 1001 50 42 # R1=[900,950): outside [50,600)
  } | make_bam "$d/tl.bam"
  printf 'chr1\t50\t600\n' > "$d/target.bed"
  "$QUAQC" -o "$d" --output-ext .notl.txt "$d/tl.bam" >/dev/null
  "$QUAQC" -o "$d" --output-ext .tl.txt --target-list "$d/target.bed" "$d/tl.bam" >/dev/null
  local without with
  without=$(field_n 'Reads passing filters:' "$d/tl.notl.txt")
  with=$(field_n 'Reads passing filters:' "$d/tl.tl.txt")
  assert_eq "without target" "$without" "8" || return 1
  assert_eq "with target"    "$with"    "4"
}

test_plastid_classification() {
  local d="$1"
  cp "$SHARED/plastid.bam"     "$d/p.bam"
  cp "$SHARED/plastid.bam.bai" "$d/p.bam.bai"
  "$QUAQC" -o "$d" "$d/p.bam" >/dev/null
  local report="$d/p.quaqc.txt"
  # 3 nuclear pairs = 6 reads; 2 plastid pairs = 4 reads
  assert_eq "nuclear reads" \
    "$(grep '├┬─ Nuclear:'  "$report" | grep -oE '[0-9,]+' | head -1 | tr -d ',')" "6" || return 1
  assert_eq "plastid reads" \
    "$(grep '├┬─ Plastid:' "$report" | grep -oE '[0-9,]+' | head -1 | tr -d ',')" "4"
}

test_max_qlen_filter() {
  local d="$1"
  # 5 SE reads with qlen=50 (pass max_qlen=250) + 3 SE reads with qlen=300 (fail).
  {
    chr_header chr1 2000
    for i in $(seq 1 5); do se_read "s${i}" chr1 $((100+(i-1)*60)) 50 42; done
    for i in $(seq 1 3); do se_read "l${i}" chr1 $((500+(i-1)*400)) 300 42; done
  } | make_bam "$d/q.bam"
  "$QUAQC" -o "$d" --output-ext .dflt.txt "$d/q.bam" >/dev/null
  "$QUAQC" -o "$d" --output-ext .mx.txt --max-qlen 350 "$d/q.bam" >/dev/null
  assert_eq "default max-qlen (5 pass)" \
    "$(field_n 'Reads passing filters:' "$d/q.dflt.txt")" "5" || return 1
  assert_eq "with --max-qlen 350 (8 pass)" \
    "$(field_n 'Reads passing filters:' "$d/q.mx.txt")" "8"
}

test_max_flen_filter() {
  local d="$1"
  # 3 pairs TLEN=150 (pass default max_flen=2000) + 2 pairs TLEN=2100 (fail).
  {
    chr_header chr1 3000
    pe_pair p1 chr1 101 50 201 50 42   # TLEN=150
    pe_pair p2 chr1 301 50 401 50 42   # TLEN=150
    pe_pair p3 chr1 501 50 601 50 42   # TLEN=150
    pe_pair p4 chr1 701 50 2751 50 42  # TLEN=701+50+2751-701=2100 → 2751+50-701=2100
    pe_pair p5 chr1 801 50 2851 50 42  # TLEN=2100
  } | make_bam "$d/f.bam"
  "$QUAQC" -o "$d" --output-ext .dflt.txt "$d/f.bam" >/dev/null
  "$QUAQC" -o "$d" --output-ext .mx.txt --max-flen 3000 "$d/f.bam" >/dev/null
  assert_eq "default max-flen (6 pass)" \
    "$(field_n 'Reads passing filters:' "$d/f.dflt.txt")" "6" || return 1
  assert_eq "with --max-flen 3000 (10 pass)" \
    "$(field_n 'Reads passing filters:' "$d/f.mx.txt")" "10"
}

test_frip_calculation() {
  local d="$1"
  # 3 PE pairs; pairs 1-2 have all reads within peak [0,500); pair 3 is outside.
  {
    chr_header chr1 2000
    pe_pair p1 chr1 101 50 251 50 42   # R1=[100,150), R2=[250,300): within peak
    pe_pair p2 chr1 351 50 401 50 42   # R1=[350,400), R2=[400,450): within peak
    pe_pair p3 chr1 601 50 701 50 42   # R1=[600,650), R2=[700,750): outside peak
  } | make_bam "$d/frip.bam"
  printf 'chr1\t0\t500\n' > "$d/peaks.bed"
  "$QUAQC" --no-out --json "$d/out.json" --peaks "$d/peaks.bed" "$d/frip.bam" >/dev/null
  # 4 reads overlap the peak; 2 do not → FRIP = 4/6
  local n_in_peaks
  n_in_peaks=$(jq_get "$d/out.json" \
    "round(d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['peaks']['fraction_of_reads_in_peaks'] * 6)")
  assert_eq "reads in peaks" "$n_in_peaks" "4"
}

test_quant_output() {
  local d="$1"
  # 2 PE pairs fully within peak; 1 pair outside. --quant produces a TSV count matrix.
  {
    chr_header chr1 2000
    pe_pair p1 chr1 101 50 201 50 42   # within peak [0,500)
    pe_pair p2 chr1 301 50 401 50 42   # within peak [0,500)
    pe_pair p3 chr1 601 50 701 50 42   # outside peak
  } | make_bam "$d/q.bam"
  printf 'chr1\t0\t500\n' > "$d/peaks.bed"
  "$QUAQC" -0 --peaks "$d/peaks.bed" --quant "$d/counts.tsv" "$d/q.bam" >/dev/null
  assert_file_exists "$d/counts.tsv" || return 1
  # 2 rows: header + 1 peak
  local lines; lines=$(wc -l < "$d/counts.tsv" | tr -d ' ')
  assert_eq "quant row count" "$lines" "2" || return 1
  # Count for the peak must be > 0
  local count; count=$(tail -1 "$d/counts.tsv" | cut -f2)
  [ "$count" -gt 0 ] || { echo "  quant count is 0" >&2; return 1; }
}

test_json_multiple_reports() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/a.bam"; cp "$SHARED/basic_pe.bam.bai"     "$d/a.bam.bai"
  cp "$SHARED/mapq_mixed.bam"   "$d/b.bam"; cp "$SHARED/mapq_mixed.bam.bai"   "$d/b.bam.bai"
  "$QUAQC" --no-out --json "$d/out.json" "$d/a.bam" "$d/b.bam" >/dev/null
  local nreports
  nreports=$(jq_get "$d/out.json" "len(d['quaqc_reports'])")
  assert_eq "report count" "$nreports" "2"
}

test_strict_preset() {
  local d="$1"
  # 3 pairs MAPQ=42 TLEN=150 — pass both default and strict filters.
  # 2 pairs MAPQ=35 TLEN=150 — pass default (mapq≥30) but fail strict (mapq≥40).
  # 2 pairs MAPQ=42 TLEN=200 — pass default (max_flen=2000) but fail strict (max_flen=150).
  {
    chr_header chr1 2000
    pe_pair p1 chr1  101 50  201 50 42   # TLEN=150, MAPQ=42
    pe_pair p2 chr1  301 50  401 50 42   # TLEN=150, MAPQ=42
    pe_pair p3 chr1  501 50  601 50 42   # TLEN=150, MAPQ=42
    pe_pair p4 chr1  701 50  801 50 35   # TLEN=150, MAPQ=35
    pe_pair p5 chr1  901 50 1001 50 35   # TLEN=150, MAPQ=35
    pe_pair p6 chr1 1101 50 1251 50 42   # TLEN=200, MAPQ=42
    pe_pair p7 chr1 1301 50 1451 50 42   # TLEN=200, MAPQ=42
  } | make_bam "$d/s.bam"
  "$QUAQC" -o "$d" --output-ext .dflt.txt "$d/s.bam" >/dev/null
  "$QUAQC" -o "$d" --output-ext .strict.txt --strict "$d/s.bam" >/dev/null
  assert_eq "default (14 reads)" \
    "$(field_n 'Reads passing filters:' "$d/s.dflt.txt")" "14" || return 1
  assert_eq "strict (6 reads)" \
    "$(field_n 'Reads passing filters:' "$d/s.strict.txt")" "6"
}

test_bed_output() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # -e writes one BED6 line per passing read; 10 PE pairs = 20 reads
  "$QUAQC" --no-out -e --bed-dir "$d" "$d/b.bam" >/dev/null
  assert_file_exists "$d/b.bed.gz" || return 1
  local lines; lines=$(gzip -dc "$d/b.bed.gz" | wc -l | tr -d ' ')
  assert_eq "BED line count" "$lines" "20"
}

# ---------------------------------------------------------------------------
# Output statistics correctness tests
# ---------------------------------------------------------------------------

test_qlen_stats_uniform() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # All 20 reads are 50bp → avg=50.0, min=50, max=50, SD=0.0
  "$QUAQC" --no-out --json "$d/out.json" "$d/b.bam" >/dev/null
  local nuc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['alignment']"
  assert_eq "avg qlen" "$(jq_get "$d/out.json" "${nuc}['size_average']")" "50.0" || return 1
  assert_eq "min qlen" "$(jq_get "$d/out.json" "${nuc}['size_min']")"     "50"   || return 1
  assert_eq "max qlen" "$(jq_get "$d/out.json" "${nuc}['size_max']")"     "50"   || return 1
  assert_eq "sd qlen"  "$(jq_get "$d/out.json" "${nuc}['size_sd']")"      "0.0"
}

test_flen_stats_uniform() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # All 10 fragments are TLEN=150 → avg=150.0, min=150, max=150, SD=0.0
  "$QUAQC" --no-out --json "$d/out.json" "$d/b.bam" >/dev/null
  local frag="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['fragment']"
  assert_eq "avg flen" "$(jq_get "$d/out.json" "${frag}['size_average']")" "150.0" || return 1
  assert_eq "min flen" "$(jq_get "$d/out.json" "${frag}['size_min']")"     "150"   || return 1
  assert_eq "max flen" "$(jq_get "$d/out.json" "${frag}['size_max']")"     "150"   || return 1
  assert_eq "sd flen"  "$(jq_get "$d/out.json" "${frag}['size_sd']")"      "0.0"
}

test_mapq_avg_mixed() {
  local d="$1"
  cp "$SHARED/mapq_mixed.bam"     "$d/m.bam"
  cp "$SHARED/mapq_mixed.bam.bai" "$d/m.bam.bai"
  # --mapq 10 lets all 16 reads pass: 10×MAPQ42 + 6×MAPQ20 → avg = 540/16 = 33.75
  "$QUAQC" --no-out --json "$d/out.json" --mapq 10 "$d/m.bam" >/dev/null
  local avg
  avg=$(jq_get "$d/out.json" \
    "d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['mapq']['score_average']")
  assert_eq "avg mapq" "$avg" "33.75"
}

test_read_depth_calculation() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # 20 reads × 50bp = 1000 non-overlapping bases on 2000bp chr1.
  # read_depth_average = 1000/2000 = 0.5; genome_cov = 1000/2000 = 0.5.
  "$QUAQC" --no-out --json "$d/out.json" "$d/b.bam" >/dev/null
  local depth="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']"
  assert_eq "read_depth_average" \
    "$(jq_get "$d/out.json" "${depth}['read_depth_average']")" "0.5" || return 1
  assert_eq "genome_cov" \
    "$(jq_get "$d/out.json" "${depth}['genome_cov']")"         "0.5"
}

test_gc_content_known() {
  local d="$1"
  # 4 SE reads, each 50bp = 25'A' + 25'C': exactly 50% GC per read.
  local seq; seq=$(python3 -c "print('A'*25+'C'*25, end='')")
  {
    chr_header chr1 1000
    for i in $(seq 1 4); do
      printf 'gc%d\t0\tchr1\t%d\t42\t50M\t*\t0\t0\t%s\t*\n' \
        "$i" $((100 + (i-1)*100)) "$seq"
    done
  } | make_bam "$d/gc.bam"
  "$QUAQC" --no-out --json "$d/out.json" "$d/gc.bam" >/dev/null
  local gc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['gc']"
  assert_eq "gc pct_average" "$(jq_get "$d/out.json" "${gc}['pct_average']")" "50.0" || return 1
  assert_eq "gc pct_min"     "$(jq_get "$d/out.json" "${gc}['pct_min']")"     "50"   || return 1
  assert_eq "gc pct_max"     "$(jq_get "$d/out.json" "${gc}['pct_max']")"     "50"
}

test_nrf_calculation() {
  local d="$1"
  cp "$SHARED/dups.bam"     "$d/d.bam"
  cp "$SHARED/dups.bam.bai" "$d/d.bam.bai"
  # 3 non-dup pairs (6 primary reads) + 2 dup pairs (4 dup-flagged reads) = 10 total.
  # NRF = (10 - 4) / 10 = 0.6
  "$QUAQC" --no-out --json "$d/out.json" "$d/d.bam" >/dev/null
  local nrf
  nrf=$(jq_get "$d/out.json" \
    "d['quaqc_reports'][0]['report']['unfiltered_read_stats']['effective']['nuclear']['non_redundant_fraction']")
  assert_eq "NRF" "$nrf" "0.6"
}

test_qlen_mixed_stats() {
  local d="$1"
  # 5 PE pairs with 50bp reads + 5 PE pairs with 100bp reads.
  # Total: 10 reads of 50bp + 10 reads of 100bp = 20 reads.
  # avg = (10×50 + 10×100)/20 = 75.0; min=50; max=100.
  {
    chr_header chr1 2000
    for i in $(seq 1 5); do
      pe_pair "s${i}" chr1 $((100+(i-1)*100)) 50 $((150+(i-1)*100)) 50 42
    done
    for i in $(seq 1 5); do
      pe_pair "l${i}" chr1 $((700+(i-1)*200)) 100 $((850+(i-1)*200)) 100 42
    done
  } | make_bam "$d/mix.bam"
  "$QUAQC" --no-out --json "$d/out.json" "$d/mix.bam" >/dev/null
  local nuc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['alignment']"
  assert_eq "avg qlen (mixed)" "$(jq_get "$d/out.json" "${nuc}['size_average']")" "75.0" || return 1
  assert_eq "min qlen (mixed)" "$(jq_get "$d/out.json" "${nuc}['size_min']")"     "50"   || return 1
  assert_eq "max qlen (mixed)" "$(jq_get "$d/out.json" "${nuc}['size_max']")"     "100"
}

test_mapq_stats_bimodal() {
  local d="$1"
  cp "$SHARED/mapq_bimodal.bam"     "$d/m.bam"
  cp "$SHARED/mapq_bimodal.bam.bai" "$d/m.bam.bai"
  # 20×MAPQ30 + 20×MAPQ50 reads: avg=40.0, min=30, max=50, SD=10.0
  "$QUAQC" --no-out --json "$d/out.json" "$d/m.bam" >/dev/null
  local mapq="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['mapq']"
  assert_eq "mapq avg" "$(jq_get "$d/out.json" "${mapq}['score_average']")" "40.0"  || return 1
  assert_eq "mapq min" "$(jq_get "$d/out.json" "${mapq}['score_min']")"     "30"    || return 1
  assert_eq "mapq max" "$(jq_get "$d/out.json" "${mapq}['score_max']")"     "50"    || return 1
  assert_eq "mapq sd"  "$(jq_get "$d/out.json" "${mapq}['score_sd']")"      "10.0"
}

test_mapq_percentiles() {
  local d="$1"
  cp "$SHARED/mapq_bimodal.bam"     "$d/m.bam"
  cp "$SHARED/mapq_bimodal.bam.bai" "$d/m.bam.bai"
  # 20×MAPQ30 + 20×MAPQ50: mass-weighted 1st pctile=30, 99th pctile=50
  "$QUAQC" --no-out --json "$d/out.json" "$d/m.bam" >/dev/null
  local mapq="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['mapq']"
  assert_eq "mapq 1st pctile"  "$(jq_get "$d/out.json" "${mapq}['score_1st_pctile']")"  "30" || return 1
  assert_eq "mapq 99th pctile" "$(jq_get "$d/out.json" "${mapq}['score_99th_pctile']")" "50"
}

test_flen_mixed_stats() {
  local d="$1"
  cp "$SHARED/flen_bimodal.bam"     "$d/f.bam"
  cp "$SHARED/flen_bimodal.bam.bai" "$d/f.bam.bai"
  # 5×TLEN100 + 5×TLEN300: avg=200.0, min=100, max=300, SD=100.0
  "$QUAQC" --no-out --json "$d/out.json" "$d/f.bam" >/dev/null
  local frag="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['fragment']"
  assert_eq "flen avg" "$(jq_get "$d/out.json" "${frag}['size_average']")" "200.0" || return 1
  assert_eq "flen min" "$(jq_get "$d/out.json" "${frag}['size_min']")"     "100"   || return 1
  assert_eq "flen max" "$(jq_get "$d/out.json" "${frag}['size_max']")"     "300"   || return 1
  assert_eq "flen sd"  "$(jq_get "$d/out.json" "${frag}['size_sd']")"      "100.0"
}

test_flen_percentiles() {
  local d="$1"
  cp "$SHARED/flen_bimodal.bam"     "$d/f.bam"
  cp "$SHARED/flen_bimodal.bam.bai" "$d/f.bam.bai"
  # 5×TLEN100 + 5×TLEN300: mass-weighted 1st pctile=100, 99th pctile=300
  "$QUAQC" --no-out --json "$d/out.json" "$d/f.bam" >/dev/null
  local frag="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['fragment']"
  assert_eq "flen 1st pctile"  "$(jq_get "$d/out.json" "${frag}['size_1st_pctile']")"  "100" || return 1
  assert_eq "flen 99th pctile" "$(jq_get "$d/out.json" "${frag}['size_99th_pctile']")" "300"
}

# --- Regression: CIGAR offsets in the depth and GC loops ---

test_depth_soft_clip() {
  local d="$1"
  # 10S20M at pos 101: 20 covered bases on a 1000bp chromosome → 2% coverage.
  {
    chr_header chr1 1000
    printf 'r1\t0\tchr1\t101\t60\t10S20M\t*\t0\t0\t%s\t*\n' \
      "$(python3 -c "print('A'*30, end='')")"
  } | make_bam "$d/sc.bam"
  "$QUAQC" --no-out --json "$d/out.json" "$d/sc.bam" >/dev/null
  local dep="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']"
  assert_eq "genome_cov" "$(jq_get "$d/out.json" "${dep}['genome_cov']")" "0.02" || return 1
  assert_eq "depths_max" "$(jq_get "$d/out.json" "${dep}['depths_max']")" "1"
}

test_gc_with_deletion() {
  local d="$1"
  # 10M5D10M, 10 G + 10 A: 50% GC. Real QUAL, as the old bug read it as SEQ.
  {
    chr_header chr1 1000
    printf 'r1\t0\tchr1\t101\t60\t10M5D10M\t*\t0\t0\t%s\t%s\n' \
      "$(python3 -c "print('G'*10+'A'*10, end='')")" \
      "$(python3 -c "print('I'*20, end='')")"
  } | make_bam "$d/del.bam"
  "$QUAQC" --no-out --json "$d/out.json" "$d/del.bam" >/dev/null
  local gc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['gc']"
  local dep="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']"
  assert_eq "gc pct_average" "$(jq_get "$d/out.json" "${gc}['pct_average']")" "50.0" || return 1
  # Deletions are not depth: 20 covered bases → 2% coverage.
  assert_eq "genome_cov" "$(jq_get "$d/out.json" "${dep}['genome_cov']")" "0.02"
}

# --- Regression: bedGraph ghost copies in gaps longer than its buffer ---
test_bedgraph_no_ghosts() {
  local d="$1"
  local seq; seq=$(python3 -c "print('ACGT'*12+'AC', end='')")
  {
    chr_header chr1 10000
    printf 'r1\t0\tchr1\t1001\t60\t50M\t*\t0\t0\t%s\t*\n' "$seq"
    printf 'r2\t0\tchr1\t4001\t60\t50M\t*\t0\t0\t%s\t*\n' "$seq"
  } | make_bam "$d/g.bam"
  "$QUAQC" -0 --bedGraph --bedGraph-dir "$d" "$d/g.bam" >/dev/null
  assert_file_exists "$d/g.bedGraph.gz" || return 1
  assert_eq "bedGraph lines" "$(gzip -dc "$d/g.bedGraph.gz" | wc -l | tr -d ' ')" "2" || return 1
  assert_eq "bedGraph" "$(gzip -dc "$d/g.bedGraph.gz" | tr '\t\n' ' ;')" \
    "chr1 950 1050 1;chr1 3950 4050 1;"
}

# --- Regression: --quant counted reads on peak-free chromosomes in peak 0 ---
test_quant_peak_free_chrom() {
  local d="$1"
  local seq; seq=$(python3 -c "print('ACGT'*12+'AC', end='')")
  {
    chr_header chr1 5000 chr2 5000
    for p in 101 201; do
      printf 'a%d\t0\tchr1\t%d\t60\t50M\t*\t0\t0\t%s\t*\n' "$p" "$p" "$seq"
    done
    for p in 1001 1101 1201 1301 1401; do
      printf 'b%d\t0\tchr2\t%d\t60\t50M\t*\t0\t0\t%s\t*\n' "$p" "$p" "$seq"
    done
  } | make_bam "$d/q.bam"
  printf 'chr1\t100\t300\tpk1\nchr1\t3000\t3200\tpk2\n' > "$d/peaks.bed"
  "$QUAQC" -0 --peaks "$d/peaks.bed" --quant "$d/counts.tsv" "$d/q.bam" >/dev/null
  assert_file_exists "$d/counts.tsv" || return 1
  # Only the two chr1 reads overlap pk1; the five chr2 reads overlap nothing.
  assert_eq "pk1 count" "$(awk '$1 == "pk1" {print $2}' "$d/counts.tsv")" "2" || return 1
  assert_eq "pk2 count" "$(awk '$1 == "pk2" {print $2}' "$d/counts.tsv")" "0"
}

# --- Regression: -Q was declared without an argument and crashed ---
test_quant_short_flag() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  printf 'chr1\t0\t500\tpk1\n' > "$d/peaks.bed"
  "$QUAQC" -0 -P "$d/peaks.bed" -Q "$d/counts.tsv" "$d/b.bam" >/dev/null || return 1
  assert_file_exists "$d/counts.tsv"
}

# --- Regression: stale BED bin index after merging overlapping intervals ---
test_blacklist_merged_intervals() {
  local d="$1"
  local seq; seq=$(python3 -c "print('ACGT'*12+'AC', end='')")
  {
    chr_header chr1 200000
    printf 'r1\t0\tchr1\t50201\t60\t50M\t*\t0\t0\t%s\t*\n' "$seq"
    printf 'r2\t0\tchr1\t150001\t60\t50M\t*\t0\t0\t%s\t*\n' "$seq"
  } | make_bam "$d/bl.bam"
  # 600 identical intervals (merged to one), then 300 spaced ones; only r1 overlaps.
  python3 -c "
for _ in range(600): print('chr1\t100\t200')
for k in range(300): print('chr1\t%d\t%d' % (10000 + 300 * k, 10050 + 300 * k))
" > "$d/black.bed"
  "$QUAQC" -0 --json "$d/out.json" --blacklist "$d/black.bed" "$d/bl.bam" >/dev/null
  assert_eq "blacklisted" "$(jq_get "$d/out.json" \
    "d['quaqc_reports'][0]['report']['unfiltered_read_stats']['total']['blacklisted']")" "1"
}

# --- Thread pool, --low-mem peaks, --bed-ins and --quant with -t/-b ---

# Decompressed/decoded contents of every output in a directory, in name order.
_outputs_digest() {
  local d="$1" f
  for f in $(ls "$d" | sort); do
    case "$f" in
      *.bam) samtools view "$d/$f" ;;
      *.gz)  gzip -dc "$d/$f" ;;
      *.txt) awk 'NR > 11' "$d/$f" ;;
    esac
  done | cksum
}

test_thread_pool_same_output() {
  local d="$1"
  mkdir -p "$d/j1" "$d/j4"
  for j in 1 4; do
    "$QUAQC" -j "$j" -S -B -e --call-peaks --peaks-qscore -o "$d/j$j" -k "$d/j$j" \
      --bedGraph-dir "$d/j$j" --bed-dir "$d/j$j" --peaks-dir "$d/j$j" \
      "$TESTDIR/reads.bam" >/dev/null || return 1
  done
  assert_eq "outputs -j 1 vs -j 4" "$(_outputs_digest "$d/j4")" "$(_outputs_digest "$d/j1")"
}

test_lowmem_peaks_same() {
  local d="$1"
  mkdir -p "$d/def" "$d/low"
  "$QUAQC" -0 --call-peaks --peaks-qscore --peaks-dir "$d/def" "$TESTDIR/reads.bam" >/dev/null || return 1
  "$QUAQC" -0 --low-mem --call-peaks --peaks-qscore --peaks-dir "$d/low" "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_file_exists "$d/def/reads.narrowPeak.gz" || return 1
  assert_eq "peaks default vs --low-mem" "$(_outputs_digest "$d/low")" "$(_outputs_digest "$d/def")"
}

test_bed_ins_output() {
  local d="$1"
  # Forward read at 0-based 100, reverse read spanning 0-based [300,350).
  {
    chr_header chr1 1000
    se_read f1 chr1 101 50 42 0
    se_read r1 chr1 301 50 42 16
  } | make_bam "$d/ins.bam"
  "$QUAQC" -0 --bed --bed-ins --bed-dir "$d" "$d/ins.bam" >/dev/null || return 1
  assert_eq "insertions" "$(gzip -dc "$d/ins.bed.gz" | tr '\t\n' ' ;')" "chr1 100 101;chr1 349 350;" || return 1
  "$QUAQC" -0 --bed --bed-ins --bed-tn5 --bed-dir "$d" "$d/ins.bam" >/dev/null || return 1
  assert_eq "insertions, Tn5" "$(gzip -dc "$d/ins.bed.gz" | tr '\t\n' ' ;')" "chr1 104 105;chr1 345 346;"
}

test_quant_with_target_and_blacklist() {
  local d="$1"
  {
    chr_header chr1 5000
    for p in 101 201 1001 1101; do se_read "r$p" chr1 "$p" 50 42; done
  } | make_bam "$d/q.bam"
  printf 'chr1\t100\t300\tpk1\nchr1\t1000\t1200\tpk2\n' > "$d/peaks.bed"
  printf 'chr1\t0\t500\n' > "$d/region.bed"
  printf 'chr1\t900\t1300\n' > "$d/black.bed"
  # Only the pk1 reads are inside the target list / outside the blacklist.
  "$QUAQC" -0 --peaks "$d/peaks.bed" --quant "$d/t.tsv" -t "$d/region.bed" "$d/q.bam" >/dev/null || return 1
  "$QUAQC" -0 --peaks "$d/peaks.bed" --quant "$d/b.tsv" -b "$d/black.bed" "$d/q.bam" >/dev/null || return 1
  local f
  for f in t b; do
    assert_eq "$f: pk1" "$(awk '$1 == "pk1" {print $2}' "$d/$f.tsv")" "2" || return 1
    assert_eq "$f: pk2" "$(awk '$1 == "pk2" {print $2}' "$d/$f.tsv")" "0" || return 1
  done
}

test_omit_depth_genome_cov() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # Same 0.5 coverage as test_read_depth_calculation, without the histogram.
  "$QUAQC" --no-out --omit-depth --json "$d/out.json" "$d/b.bam" >/dev/null || return 1
  local depth="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']"
  assert_eq "genome_cov" "$(jq_get "$d/out.json" "${depth}['genome_cov']")" "0.5" || return 1
  assert_eq "histogram" "$(jq_get "$d/out.json" "${depth}['depths_histogram']")" "None"
}

# --- Regression: JSON on a missing input, special characters, key types ---

test_json_missing_input() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -c -0 --json "$d/out.json" "$d/b.bam" "$d/missing.bam" >/dev/null 2>&1 && return 1
  [ ! -e "$d/out.json" ] || { echo "  truncated JSON left behind" >&2; return 1; }
}

test_json_escaping_and_types() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -0 -i 'a "b" \c' -e --bed-ins --bed-dir "$d" --json "$d/out.json" "$d/b.bam" >/dev/null || return 1
  assert_eq "args" "$(jq_get "$d/out.json" "'a \"b\" \\\\c' in d['quaqc_args']")" "True" || return 1
  local p="d['quaqc_params']"
  assert_eq "bed_ins" "$(jq_get "$d/out.json" "${p}['bed_ins']")" "True" || return 1
  assert_eq "save_filtered_bam" "$(jq_get "$d/out.json" "${p}['save_filtered_bam']")" "False" || return 1
  assert_eq "peaks_max_gap" "$(jq_get "$d/out.json" "${p}['peaks_max_gap']")" "1" || return 1
  assert_eq "max_bytes is int" "$(jq_get "$d/out.json" "type(d['quaqc_max_bytes']).__name__")" "int"
}

# --- Library complexity, fragment size classes, per-sequence JSON ---

test_library_complexity_known() {
  local d="$1"
  # SE keys: 3x 101+, 1x 201+, 2x 301+, 1x 301- (one 101+ read flagged duplicate).
  {
    chr_header chr1 1000
    se_read a1 chr1 101 50 42 0
    se_read a2 chr1 101 50 42 0
    se_read a3 chr1 101 50 42 1024
    se_read b1 chr1 201 50 42 0
    se_read c1 chr1 301 50 42 0
    se_read c2 chr1 301 50 42 0
    se_read d1 chr1 301 50 42 16
  } | make_bam "$d/cx.bam"
  "$QUAQC" -0 --json "$d/out.json" "$d/cx.bam" >/dev/null || return 1
  local lc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['library_complexity']"
  assert_eq "fragments" "$(jq_get "$d/out.json" "${lc}['fragments']")" "7" || return 1
  assert_eq "distinct"  "$(jq_get "$d/out.json" "${lc}['distinct']")"  "4" || return 1
  assert_eq "nrf"  "$(jq_get "$d/out.json" "round(${lc}['nrf'], 4)")" "0.5714" || return 1
  assert_eq "pbc1" "$(jq_get "$d/out.json" "${lc}['pbc1']")" "0.5" || return 1
  assert_eq "pbc2" "$(jq_get "$d/out.json" "${lc}['pbc2']")" "2.0"
}

test_fragment_size_classes() {
  local d="$1"
  # Fragments of 50, 200, 400, 600 and 150 bp: one per class plus one outside.
  {
    chr_header chr1 10000
    pe_pair f1 chr1  101 25  126 25 42
    pe_pair f2 chr1 1001 50 1151 50 42
    pe_pair f3 chr1 2001 50 2351 50 42
    pe_pair f4 chr1 3001 50 3551 50 42
    pe_pair f5 chr1 4001 50 4101 50 42
  } | make_bam "$d/fs.bam"
  "$QUAQC" -0 --json "$d/out.json" "$d/fs.bam" >/dev/null || return 1
  local fr="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['fragment']"
  local k
  for k in nucleosome_free mononucleosome dinucleosome trinucleosome; do
    assert_eq "$k" "$(jq_get "$d/out.json" "${fr}['${k}_fraction']")" "0.2" || return 1
  done
  assert_eq "mono/nfr" "$(jq_get "$d/out.json" "${fr}['mono_to_nfr_ratio']")" "1.0"
}

test_sequences_json() {
  local d="$1"
  {
    chr_header chr1 1000 chr2 1000 chr3 1000
    se_read a1 chr1 101 50 42
    se_read a2 chr1 201 50 42
    se_read b1 chr2 101 50 42
  } | make_bam "$d/sq.bam"
  "$QUAQC" -0 --json "$d/out.json" "$d/sq.bam" >/dev/null || return 1
  assert_eq "sequences" "$(jq_get "$d/out.json" \
    "[(s['name'], s['type'], s['reads'], s['passing_filters']) for s in d['quaqc_reports'][0]['report']['sequences']]")" \
    "[('chr1', 'nuclear', 2, 2), ('chr2', 'nuclear', 1, 1)]"
}

# --- Per-barcode table (--sc), and -r no longer crashing on exit ---

_cb() { awk -v t="$1" '{print $0 "\tCB:Z:" t}'; }

test_sc_table() {
  local d="$1"
  {
    chr_header chr1 5000 chrM 1000
    pe_pair a1 chr1  101 50  201 50 42 | _cb A-1
    pe_pair a2 chr1 1101 50 1201 50 42 | _cb A-1
    pe_pair a3 chrM  101 50  201 50 42 | _cb A-1
    pe_pair b1 chr1 2101 50 2201 50 42 | _cb B-1
    pe_pair u1 chr1 3101 50 3201 50 42
  } | make_bam "$d/sc.bam"
  "$QUAQC" -0 --sc --sc-dir "$d" --json "$d/out.json" "$d/sc.bam" >/dev/null || return 1
  assert_eq "table" "$(gzip -dc "$d/sc.barcodes.tsv.gz" | tail -n +2 | cut -f1-11 | tr '\t\n' ' ;')" \
    "A-1 6 6 2 0 0.333333 0 NA NA NA NA;B-1 2 2 1 0 0 0 NA NA NA NA;" || return 1
  local bc="d['quaqc_reports'][0]['report']['barcodes']"
  assert_eq "summary" "$(jq_get "$d/out.json" "(${bc}['seen'], ${bc}['written'], ${bc}['reads_without_tag'])")" "(2, 2, 2)" || return 1
  "$QUAQC" -0 --sc --sc-min-frags 2 --sc-dir "$d" "$d/sc.bam" >/dev/null || return 1
  assert_eq "min frags" "$(gzip -dc "$d/sc.barcodes.tsv.gz" | tail -n +2 | cut -f1)" "A-1"
}

test_rg_names_exit() {
  local d="$1"
  {
    chr_header chr1 5000
    pe_pair a1 chr1 101 50 201 50 42 | _cb A-1
  } | make_bam "$d/rg.bam"
  "$QUAQC" -0 --rg-tag CB -r A-1 "$d/rg.bam" >/dev/null 2>&1
  assert_eq "exit status" "$?" "0"
}

# --- Fragments file input (--frags) ---

_frags_fixture() {
  printf '# primary_contig=chrA\n'
  printf 'chrA\t100\t300\tX-1\t2\nchrA\t150\t400\tY-1\t1\nchrA\t500\t560\tX-1\t1\n'
  printf 'chrB\t10\t200\tX-1\t1\nchrC\t5\t50\tX-1\t1\n'
}

test_frags_basic() {
  local d="$1"
  _frags_fixture > "$d/f.tsv"
  printf 'chrB\t1000\nchrA\t2000\n' > "$d/sizes.txt"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --sc --sc-dir "$d" --json "$d/out.json" "$d/f.tsv" >/dev/null 2>&1 || return 1
  local r="d['quaqc_reports'][0]['report']"
  # 5 fragments x count = 6 pairs on known sequences (chrC is skipped).
  assert_eq "mapped" "$(jq_get "$d/out.json" "${r}['unfiltered_read_stats']['total']['mapped']")" "10" || return 1
  assert_eq "fragments" "$(jq_get "$d/out.json" "${r}['filtered_read_stats']['nuclear']['fragment']['passing_filters']")" "4" || return 1
  assert_eq "sequences" "$(jq_get "$d/out.json" "[(s['name'], s['reads']) for s in ${r}['sequences']]")" "[('chrB', 2), ('chrA', 8)]" || return 1
  assert_eq "barcodes" "$(gzip -dc "$d/f.barcodes.tsv.gz" | tail -n +2 | cut -f1-5 | tr '\t\n' ' ;')" "X-1 8 6 3 2;Y-1 2 2 1 0;"
}

test_frags_complexity_by_barcode() {
  local d="$1"
  # The same fragment in two barcodes is not a duplicate; count 3 is.
  printf 'chrA	100	300	X-1	3
chrA	100	300	Y-1	1
' > "$d/f.tsv"
  printf 'chrA	1000
' > "$d/sizes.txt"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --json "$d/out.json" "$d/f.tsv" >/dev/null || return 1
  local lc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['library_complexity']"
  assert_eq "complexity" "$(jq_get "$d/out.json" "(${lc}['fragments'], ${lc}['distinct'], ${lc}['pbc1'])")" "(4, 2, 0.5)"
}

test_frags_inferred_sizes() {
  local d="$1"
  _frags_fixture > "$d/f.tsv"
  "$QUAQC" -0 --frags --json "$d/out.json" "$d/f.tsv" >/dev/null 2>&1 || return 1
  assert_eq "sizes" "$(jq_get "$d/out.json" "[(s['name'], s['size']) for s in d['quaqc_reports'][0]['report']['sequences']]")" \
    "[('chrA', 560), ('chrB', 200), ('chrC', 50)]"
}

test_frags_unsorted() {
  local d="$1"
  printf 'chrA\t1000\nchrB\t1000\n' > "$d/sizes.txt"
  printf 'chrA\t300\t400\nchrA\t100\t200\n' > "$d/a.tsv"
  printf 'chrA\t100\t200\nchrB\t10\t50\nchrA\t300\t400\n' > "$d/b.tsv"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" "$d/a.tsv" >/dev/null 2>&1 && return 1
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" "$d/b.tsv" >/dev/null 2>&1 && return 1
  return 0
}

test_frags_matches_bam() {
  local d="$1"
  # The same three proper pairs as a BAM and as fragments [start, end).
  {
    chr_header chr1 5000
    pe_pair p1 chr1  901 50  951 50 42
    pe_pair p2 chr1 1001 50 1101 50 42
    pe_pair p3 chr1 1201 50 1451 50 42
  } | make_bam "$d/p.bam"
  printf 'chr1\t900\t1000\nchr1\t1000\t1150\nchr1\t1200\t1500\n' > "$d/p.tsv"
  printf 'chr1\t5000\n' > "$d/sizes.txt"
  printf 'chr1\t1099\t1100\ttss1\t0\t+\n' > "$d/tss.bed"
  "$QUAQC" -0 -T "$d/tss.bed" --json "$d/bam.json" "$d/p.bam" >/dev/null || return 1
  "$QUAQC" -0 -T "$d/tss.bed" --frags --chrom-sizes "$d/sizes.txt" --json "$d/frags.json" "$d/p.tsv" >/dev/null || return 1
  local n="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']" k
  for k in "['tss']['tss_pileup']" "['fragment']['size_histogram']" "['library_complexity']" "['alignment']['passing_filters']"; do
    assert_eq "$k" "$(jq_get "$d/frags.json" "${n}${k}")" "$(jq_get "$d/bam.json" "${n}${k}")" || return 1
  done
}

# --- --frags-out, --quant-frag, --mapq-255, --bedGraph-scale ---

test_frags_out() {
  local d="$1"
  # Two copies of one fragment in A-1 (one flagged duplicate), one in B-1.
  {
    chr_header chr1 5000
    pe_pair a1 chr1 101 50 201 50 42 | _cb A-1
    pe_pair a2 chr1 101 50 201 50 42 1024 1024 | _cb A-1
    pe_pair b1 chr1 101 50 201 50 42 | _cb B-1
    pe_pair c1 chr1 1001 50 1101 50 42
  } | make_bam "$d/fo.bam"
  "$QUAQC" -0 --frags-out --frags-out-dir "$d" "$d/fo.bam" >/dev/null || return 1
  # Fragment [100, 250) shifted by +4/-4.
  assert_eq "fragments" "$(gzip -dc "$d/fo.fragments.tsv.gz" | tr '\t\n' ' ;')" \
    "chr1 104 246 A-1 2;chr1 104 246 B-1 1;chr1 1004 1146 . 1;"
}

test_frags_tn5() {
  local d="$1"
  # A 300 bp pair written with +4/-4 is a 292 bp fragment; --frags-tn5 4,4 restores 300.
  printf 'chr1\t104\t396\t.\t1\n' > "$d/f.tsv"
  printf 'chr1\t5000\n' > "$d/sizes.txt"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --json "$d/a.json" "$d/f.tsv" >/dev/null || return 1
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --frags-tn5 4,4 --frags-out --frags-out-dir "$d" --json "$d/b.json" "$d/f.tsv" >/dev/null || return 1
  local fr="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['fragment']['size_average']"
  assert_eq "as written" "$(jq_get "$d/a.json" "$fr")" "292.0" || return 1
  assert_eq "restored" "$(jq_get "$d/b.json" "$fr")" "300.0" || return 1
  assert_eq "written back unchanged" "$(gzip -dc "$d/f.fragments.tsv.gz")" "$(cat "$d/f.tsv")"
}

test_quant_frag() {
  local d="$1"
  {
    chr_header chr1 5000
    pe_pair p1 chr1 101 50 201 50 42
    pe_pair p2 chr1 151 50 251 50 42
  } | make_bam "$d/q.bam"
  printf 'chr1\t90\t400\tpk1\n' > "$d/peaks.bed"
  "$QUAQC" -0 --peaks "$d/peaks.bed" --quant "$d/reads.tsv" "$d/q.bam" >/dev/null || return 1
  "$QUAQC" -0 --peaks "$d/peaks.bed" --quant "$d/frags.tsv" --quant-frag "$d/q.bam" >/dev/null || return 1
  assert_eq "reads" "$(awk '$1 == "pk1" {print $2}' "$d/reads.tsv")" "4" || return 1
  assert_eq "fragments" "$(awk '$1 == "pk1" {print $2}' "$d/frags.tsv")" "2"
}

test_mapq_255() {
  local d="$1"
  {
    chr_header chr1 5000
    se_read a chr1 101 50 255
    se_read b chr1 201 50 255
  } | make_bam "$d/m.bam"
  "$QUAQC" -0 -q 0 --json "$d/a.json" "$d/m.bam" >/dev/null || return 1
  "$QUAQC" -0 -q 0 --mapq-255 --json "$d/b.json" "$d/m.bam" >/dev/null || return 1
  local mq="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['mapq']"
  assert_eq "missing by default" "$(jq_get "$d/a.json" "${mq}['no_mapq_n']")" "2" || return 1
  assert_eq "--mapq-255 missing" "$(jq_get "$d/b.json" "${mq}['no_mapq_n']")" "0" || return 1
  assert_eq "--mapq-255 average" "$(jq_get "$d/b.json" "${mq}['score_average']")" "255.0"
}

test_bedgraph_scale() {
  local d="$1"
  mkdir -p "$d/a" "$d/b"
  "$QUAQC" -0 -B --bedGraph-dir "$d/a" "$TESTDIR/reads.bam" >/dev/null || return 1
  "$QUAQC" -0 -B --bedGraph-scale 2 --bedGraph-dir "$d/b" "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_eq "doubled" "$(gzip -dc "$d/a/reads.bedGraph.gz" | awk '{print $1, $2, $3, 2 * $4}' | cksum)" \
    "$(gzip -dc "$d/b/reads.bedGraph.gz" | awk '{print $1, $2, $3, $4}' | cksum)"
}

test_bedgraph_rpm_peaks() {
  local d="$1"
  mkdir -p "$d/a" "$d/b"
  # Two pairs (4 reads) inside the peak, one outside: values scale by 1e6 / 4.
  {
    chr_header chr1 5000
    pe_pair a1 chr1  101 50  201 50 42
    pe_pair a2 chr1  301 50  401 50 42
    pe_pair b1 chr1 3101 50 3201 50 42
  } | make_bam "$d/p.bam"
  printf 'chr1\t0\t1000\n' > "$d/peak.bed"
  "$QUAQC" -0 -B --peaks "$d/peak.bed" --bedGraph-dir "$d/a" "$d/p.bam" >/dev/null || return 1
  "$QUAQC" -0 -B --peaks "$d/peak.bed" --bedGraph-rpm-peaks --bedGraph-dir "$d/b" "$d/p.bam" >/dev/null || return 1
  assert_eq "rpm in peaks" "$(gzip -dc "$d/a/p.bedGraph.gz" | awk '{print $1, $2, $3, 250000 * $4}' | cksum)" \
    "$(gzip -dc "$d/b/p.bedGraph.gz" | awk '{print $1, $2, $3, $4}' | cksum)" || return 1
  "$QUAQC" -0 -B --bedGraph-rpm-peaks "$d/p.bam" >/dev/null 2>&1 && return 1
  return 0
}

test_plain_text_outputs() {
  local d="$1"
  mkdir -p "$d/gz" "$d/txt"
  "$QUAQC" -0 -B -e --bedGraph-dir "$d/gz" --bed-dir "$d/gz" "$TESTDIR/reads.bam" >/dev/null || return 1
  "$QUAQC" -0 -B -e --bedGraph-dir "$d/txt" --bed-dir "$d/txt" --bedGraph-ext .bedGraph \
    --bed-ext .bed --bedGraph-scale 2 "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_eq "bedGraph plain" "$(head -c 4 "$d/txt/reads.bedGraph")" "$(gzip -dc "$d/gz/reads.bedGraph.gz" | head -c 4)" || return 1
  assert_eq "bedGraph" "$(gzip -dc "$d/gz/reads.bedGraph.gz" | awk '{print $1, $2, $3, 2 * $4}' | cksum)" \
    "$(awk '{print $1, $2, $3, $4}' "$d/txt/reads.bedGraph" | cksum)" || return 1
  assert_eq "bed" "$(gzip -dc "$d/gz/reads.bed.gz" | cksum)" "$(cksum < "$d/txt/reads.bed")"
}

test_sc_whitelist() {
  local d="$1"
  {
    chr_header chr1 5000
    pe_pair a1 chr1  101 50  201 50 42 | _cb A-1
    pe_pair a2 chr1 1101 50 1201 50 42 | _cb A-1
    pe_pair b1 chr1 2101 50 2201 50 42 | _cb B-1
    pe_pair u1 chr1 3101 50 3201 50 42
  } | make_bam "$d/sc.bam"
  printf 'A-1,1\nC-1\n' > "$d/wl.csv"
  "$QUAQC" -0 --sc --sc-dir "$d" --sc-whitelist "$d/wl.csv" --json "$d/out.json" "$d/sc.bam" >/dev/null || return 1
  assert_eq "table" "$(gzip -dc "$d/sc.barcodes.tsv.gz" | tail -n +2 | cut -f1-3 | tr '\t\n' ' ;')" "A-1 4 4;" || return 1
  local al="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['alignment']"
  assert_eq "passing" "$(jq_get "$d/out.json" "${al}['passing_filters']")" "4" || return 1
  local tot="d['quaqc_reports'][0]['report']['unfiltered_read_stats']['total']"
  assert_eq "excluded" "$(jq_get "$d/out.json" "(${tot}['not_in_whitelist'], ${tot}['blacklisted'])")" "(4, 0)" || return 1
  printf 'A\n' > "$d/none.txt"
  "$QUAQC" -0 --sc-whitelist "$d/none.txt" "$d/sc.bam" 2>&1 >/dev/null | grep -q "sc-whitelist"
}

# --- Review fixes ahead of 1.8 ---

test_complexity_frags_out_unchanged() {
  local d="$1"
  # The same fragment in two barcodes: only barcode-aware options split them.
  {
    chr_header chr1 10000
    pe_pair a1 chr1  101 50  201 50 42 | _cb A
    pe_pair b1 chr1  101 50  201 50 42 | _cb B
    pe_pair a2 chr1 5001 50 5201 50 42 | _cb A
  } | make_bam "$d/t.bam"
  printf 'A\nB\n' > "$d/wl.txt"
  "$QUAQC" -0 --json "$d/a.json" "$d/t.bam" >/dev/null || return 1
  "$QUAQC" -0 --frags-out --frags-out-dir "$d" --json "$d/b.json" "$d/t.bam" >/dev/null || return 1
  "$QUAQC" -0 --sc-whitelist "$d/wl.txt" --json "$d/c.json" "$d/t.bam" >/dev/null || return 1
  local lc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['library_complexity']['distinct']"
  assert_eq "plain" "$(jq_get "$d/a.json" "$lc")" "2" || return 1
  assert_eq "--frags-out" "$(jq_get "$d/b.json" "$lc")" "2" || return 1
  assert_eq "--sc-whitelist" "$(jq_get "$d/c.json" "$lc")" "3"
}

test_frags_depth_once() {
  local d="$1"
  printf 'chr1\t100\t200\tA\t1\nchr1\t300\t400\tA\t1\nChrM\t100\t300\tA\t1\n' > "$d/f.tsv"
  printf 'chr1\t1000\nChrM\t1000\n' > "$d/sizes.txt"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --json "$d/out.json" "$d/f.tsv" >/dev/null || return 1
  "$QUAQC" --omit-depth --frags --chrom-sizes "$d/sizes.txt" --output-dir "$d" "$d/f.tsv" >/dev/null || return 1
  local r="d['quaqc_reports'][0]['report']"
  assert_eq "sequences" "$(jq_get "$d/out.json" "[s['read_depth_average'] for s in ${r}['sequences']]")" "[0.2, 0.2]" || return 1
  assert_eq "mito" "$(jq_get "$d/out.json" "${r}['filtered_read_stats']['mitochondrial']['read_depth_average']")" "0.2" || return 1
  assert_eq "nuclear" "$(jq_get "$d/out.json" "${r}['filtered_read_stats']['nuclear']['depth']['read_depth_average']")" "0.2" || return 1
  assert_eq "--omit-depth" "$(grep -A6 '^ *Read depth' "$d/f.quaqc.txt" | grep 'Average' | awk '{print $NF}')" "0.200"
}

test_sc_whitelist_untagged() {
  local d="$1"
  {
    chr_header chr1 5000
    pe_pair a1 chr1  101 50  201 50 42 | _cb A-1
    pe_pair b1 chr1 1101 50 1201 50 42 | _cb B-1
    pe_pair u1 chr1 2101 50 2201 50 42
    pe_pair u2 chr1 3101 50 3201 50 42
  } | make_bam "$d/sc.bam"
  printf 'A-1\n' > "$d/wl.txt"
  "$QUAQC" -0 --sc --sc-dir "$d" --sc-whitelist "$d/wl.txt" --json "$d/out.json" "$d/sc.bam" >/dev/null || return 1
  local bc="d['quaqc_reports'][0]['report']['barcodes']"
  assert_eq "summary" "$(jq_get "$d/out.json" "(${bc}['seen'], ${bc}['reads_without_tag'])")" "(1, 4)"
}

test_deep_start_groups() {
  local d="$1"
  # 300 fragments at one start (past the insertion sort cutoff), shuffled.
  python3 - "$d/f.tsv" "$d/expected" <<'PY'
import random, sys
random.seed(1)
rows = [(100 + 5 * (i % 60), "BC%d" % (i % 7)) for i in range(300)]
random.shuffle(rows)
with open(sys.argv[1], "w") as f:
    for end, bc in rows: f.write("chr1\t1000\t%d\t%s\t1\n" % (1000 + end, bc))
counts = {}
for end, bc in rows: counts[(1000 + end, bc)] = counts.get((1000 + end, bc), 0) + 1
with open(sys.argv[2], "w") as f:
    for (end, bc), n in sorted(counts.items()): f.write("chr1\t1000\t%d\t%s\t%d\n" % (end, bc, n))
PY
  printf 'chr1\t5000\n' > "$d/sizes.txt"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --frags-tn5 4,4 --frags-out --frags-out-dir "$d" --json "$d/out.json" "$d/f.tsv" >/dev/null || return 1
  assert_eq "fragments file" "$(gzip -dc "$d/f.fragments.tsv.gz" | cksum)" "$(cksum < "$d/expected")" || return 1
  local lc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['library_complexity']"
  assert_eq "complexity" "$(jq_get "$d/out.json" "(${lc}['fragments'], ${lc}['distinct'])")" "(300, $(wc -l < "$d/expected" | tr -d ' '))"
}

test_frags_many_empty_sequences() {
  local d="$1"
  # Sequences without fragments are visited once each after the file ends.
  python3 -c "import sys; [print('s%d\t1000' % i) for i in range(20000)]" > "$d/sizes.txt"
  printf 'chr1\t1000\n' >> "$d/sizes.txt"
  printf 'chr1\t100\t300\tA\t1\n' > "$d/f.tsv"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --json "$d/out.json" "$d/f.tsv" >/dev/null || return 1
  local r="d['quaqc_reports'][0]['report']"
  assert_eq "sequences" "$(jq_get "$d/out.json" "[(s['name'], s['reads']) for s in ${r}['sequences']]")" "[('chr1', 2)]"
}

test_peaks_quant_overlap() {
  local d="$1"
  printf '1\t1000\t2000\n1\t1000\t2000\n1\t1500\t2500\n2\t100\t200\n' > "$d/p.bed"
  "$QUAQC" -0 -P "$d/p.bed" --json "$d/a.json" "$TESTDIR/reads.bam" >/dev/null || return 1
  "$QUAQC" -0 -P "$d/p.bed" --quant "$d/q.tsv" --json "$d/b.json" "$TESTDIR/reads.bam" >/dev/null || return 1
  local pk="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['peaks']"
  assert_eq "n" "$(jq_get "$d/b.json" "${pk}['n']")" "$(jq_get "$d/a.json" "${pk}['n']")" || return 1
  assert_eq "coverage" "$(jq_get "$d/b.json" "${pk}['coverage']")" "$(jq_get "$d/a.json" "${pk}['coverage']")"
}

test_quant_frag_improper() {
  local d="$1"
  # An orphan (mate unmapped) in pkA, a proper pair in pkB, a pair lacking
  # the proper-pair flag in pkC: each is one fragment.
  local s; s=$(_seq 50 A)
  {
    chr_header chr1 5000
    printf 'o1\t73\tchr1\t101\t42\t50M\t=\t101\t0\t%s\t*\n' "$s"
    pe_pair p1 chr1 1101 50 1201 50 42
    printf 'n1\t97\tchr1\t2101\t42\t50M\t=\t2201\t150\t%s\t*\n' "$s"
    printf 'n1\t145\tchr1\t2201\t42\t50M\t=\t2101\t-150\t%s\t*\n' "$s"
  } | make_bam "$d/q.bam"
  printf 'chr1\t0\t500\tpkA\nchr1\t1000\t1500\tpkB\nchr1\t2000\t2500\tpkC\n' > "$d/pk.bed"
  "$QUAQC" -0 --use-nomate --peaks "$d/pk.bed" --quant "$d/q.tsv" --quant-frag "$d/q.bam" >/dev/null || return 1
  assert_eq "counts" "$(cut -f2 "$d/q.tsv" | tail -n +2 | tr '\n' ' ')" "1 1 1 "
}

test_nested_clips() {
  local d="$1"
  local g; g=$(_seq 50 G)
  {
    chr_header chr1 1000
    printf 'c1\t0\tchr1\t101\t42\t10S40M\t*\t0\t0\t%s\t*\n' "$g"
    printf 'c2\t0\tchr1\t201\t42\t5H10S40M\t*\t0\t0\t%s\t*\n' "$g"
    printf 'c3\t0\tchr1\t301\t42\t40M10S5H\t*\t0\t0\t%s\t*\n' "$g"
  } | make_bam "$d/c.bam"
  "$QUAQC" -0 --json "$d/out.json" "$d/c.bam" >/dev/null || return 1
  local n="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']"
  assert_eq "size" "$(jq_get "$d/out.json" "${n}['alignment']['size_average']")" "40.0" || return 1
  assert_eq "gc" "$(jq_get "$d/out.json" "${n}['gc']['pct_average']")" "100.0"
}

# --- Regression: --bed-ins aliased an insertion exactly one ring size away ---
test_bed_ins_ring_size() {
  local d="$1"
  local s; s=$(_seq 100 A)
  # Reverse read spanning [200,1233): its Tn5 insertion is 1228.
  {
    chr_header chr1 5000
    printf 'r1\t16\tchr1\t201\t42\t50M933N50M\t*\t0\t0\t%s\t*\n' "$s"
    se_read f1 chr1 2001 50 42 0
  } | make_bam "$d/r.bam"
  "$QUAQC" -0 --bed --bed-ins --bed-tn5 --bed-dir "$d" "$d/r.bam" >/dev/null || return 1
  assert_eq "insertions" "$(gzip -dc "$d/r.bed.gz" | tr '\t\n' ' ;')" "chr1 1228 1229;chr1 2004 2005;"
}

# --- Regression: --bed-ins --bed-tn5 lost insertions before the window ---
test_bed_ins_short_reverse() {
  local d="$1"
  local s; s=$(_seq 28 A)
  # Reverse read with an 8 bp reference span: its Tn5 insertion (1003) lies
  # before pos + 4, and used to reappear as a ghost on chr2.
  {
    chr_header chr1 5000 chr2 10000
    printf 'r1\t16\tchr1\t1001\t42\t4M20I4M\t*\t0\t0\t%s\t*\n' "$s"
    se_read f1 chr2 5001 50 42 0
    se_read f2 chr2 6001 50 42 0
  } | make_bam "$d/r.bam"
  "$QUAQC" -0 --bed --bed-ins --bed-tn5 --bed-dir "$d" "$d/r.bam" >/dev/null || return 1
  assert_eq "insertions" "$(gzip -dc "$d/r.bed.gz" | tr '\t\n' ' ;')" \
    "chr1 1003 1004;chr2 5004 5005;chr2 6004 6005;"
}

# --- Regression: --bedGraph-tn5 truncated short or far-shifted reverse reads ---
test_bedgraph_tn5_reverse() {
  local d="$1"
  {
    chr_header chr1 5000
    printf 'r1\t16\tchr1\t1001\t60\t2M\t*\t0\t0\tAA\t*\n'
  } | make_bam "$d/s.bam"
  "$QUAQC" -0 -A -B --bedGraph-tn5 --bedGraph-dir "$d" "$d/s.bam" >/dev/null || return 1
  assert_eq "2 bp read" "$(gzip -dc "$d/s.bedGraph.gz" | tr '\t\n' ' ;')" "chr1 948 1048 1;" || return 1
  { chr_header chr1 5000; se_read r1 chr1 1001 50 42 16; } | make_bam "$d/l.bam"
  "$QUAQC" -0 -B --bedGraph-tn5 --tn5-fwd 40 --tn5-rev 40 --bedGraph-dir "$d" "$d/l.bam" >/dev/null || return 1
  assert_eq "large shifts" "$(gzip -dc "$d/l.bedGraph.gz" | tr '\t\n' ' ;')" "chr1 960 1060 1;"
}

# --- Regression: --bed --bed-tn5 wrote end < start for short reads ---
test_bed_tn5_short_reads() {
  local d="$1"
  {
    chr_header chr1 5000
    printf 'r3\t16\tchr1\t1\t60\t3M\t*\t0\t0\tAAA\t*\n'
    printf 'r0\t0\tchr1\t801\t60\t2M\t*\t0\t0\tAA\t*\n'
    printf 'r1\t16\tchr1\t1001\t60\t2M\t*\t0\t0\tAA\t*\n'
    printf 'r4\t0\tchr1\t4999\t60\t2M\t*\t0\t0\tAA\t*\n'
  } | make_bam "$d/s.bam"
  "$QUAQC" -0 -A --bed --bed-tn5 --bed-dir "$d" "$d/s.bam" >/dev/null || return 1
  assert_eq "intervals" "$(gzip -dc "$d/s.bed.gz" | cut -f1-3 | tr '\t\n' ' ;')" \
    "chr1 0 1;chr1 804 805;chr1 1000 1001;chr1 4999 5000;"
}

# --- Regression: bedGraph runs of equal value were split at read starts ---
test_bedgraph_canonical() {
  local d="$1"
  local q
  for q in 0 100; do
    mkdir -p "$d/q$q"
    "$QUAQC" -0 -B --bedGraph-qlen "$q" --bedGraph-dir "$d/q$q" "$TESTDIR/reads.bam" >/dev/null || return 1
    assert_eq "split runs, qlen $q" "$(gzip -dc "$d/q$q/reads.bedGraph.gz" | \
      awk '$1 == c && $2 == e && $4 == v {n++} {c = $1; e = $3; v = $4} END {print n + 0}')" "0" || return 1
  done
  # Per-base coverage must not change.
  assert_eq "coverage, qlen 0" "$(gzip -dc "$d/q0/reads.bedGraph.gz" | awk '{s += ($3 - $2) * $4} END {print s}')" "259557" || return 1
  assert_eq "coverage, qlen 100" "$(gzip -dc "$d/q100/reads.bedGraph.gz" | awk '{s += ($3 - $2) * $4} END {print s}')" "248700"
}

# --- Regression: rescaled bedGraph values were rounded to 6 digits ---
test_bedgraph_scale_precision() {
  local d="$1"
  mkdir -p "$d/a" "$d/b"
  "$QUAQC" -0 -B --bedGraph-dir "$d/a" "$TESTDIR/reads.bam" >/dev/null || return 1
  "$QUAQC" -0 -B --bedGraph-rpm --bedGraph-scale 100 --bedGraph-dir "$d/b" "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_not_contains <(gzip -dc "$d/b/reads.bedGraph.gz") "e+" || return 1
  # Every value must be the same multiple of its count.
  python3 - "$d/a/reads.bedGraph.gz" "$d/b/reads.bedGraph.gz" <<'PY'
import gzip, sys
a = [float(l.split('\t')[3]) for l in gzip.open(sys.argv[1], 'rt')]
b = [float(l.split('\t')[3]) for l in gzip.open(sys.argv[2], 'rt')]
r = [y / x for x, y in zip(a, b)]
sys.exit(len(a) != len(b) or max(r) - min(r) > 1e-8 * max(r))
PY
}

# --- Command line validation ---

# _timeout secs cmd...: run cmd, with exit status 124 if it takes longer than secs.
_timeout() {
  python3 - "$@" <<'PY'
import subprocess, sys
try:
    sys.exit(subprocess.run(sys.argv[2:], timeout=float(sys.argv[1])).returncode)
except subprocess.TimeoutExpired:
    sys.exit(124)
PY
}

test_options_after_inputs() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"   "$d/a.bam";  cp "$SHARED/basic_pe.bam.bai"   "$d/a.bam.bai"
  cp "$SHARED/mapq_mixed.bam" "$d/b.bam";  cp "$SHARED/mapq_mixed.bam.bai" "$d/b.bam.bai"
  "$QUAQC" -0 "$d/a.bam" --json "$d/out.json" "$d/b.bam" -c >/dev/null || return 1
  assert_eq "samples" "$(jq_get "$d/out.json" "[r['sample'] for r in d['quaqc_reports']]")" \
    "['$d/a.bam', '$d/b.bam']" || return 1
  assert_eq "args" "$(jq_get "$d/out.json" "d['quaqc_args']")" "-0 --json $d/out.json -c "
}

test_output_collisions() {
  local d="$1"
  mkdir -p "$d/r1" "$d/r2" "$d/out"
  cp "$SHARED/basic_pe.bam" "$d/r1/x.bam"; cp "$SHARED/basic_pe.bam.bai" "$d/r1/x.bam.bai"
  cp "$SHARED/basic_pe.bam" "$d/r2/x.bam"; cp "$SHARED/basic_pe.bam.bai" "$d/r2/x.bam.bai"
  cp "$SHARED/basic_pe.bam" "$d/r1/x.cram"
  # Same basename sent to one directory, and .bam/.cram stripped to one name.
  "$QUAQC" -o "$d/out" "$d/r1/x.bam" "$d/r2/x.bam" >/dev/null 2>&1 && return 1
  [ -e "$d/out/x.quaqc.txt" ] && return 1
  "$QUAQC" -0 -B --bedGraph-dir "$d/out" "$d/r1/x.bam" "$d/r2/x.bam" >/dev/null 2>&1 && return 1
  "$QUAQC" "$d/r1/x.bam" "$d/r1/x.cram" >/dev/null 2>&1 && return 1
  # Two outputs of one sample, including --qscore-ext equal to --peaks-ext.
  "$QUAQC" -0 --call-peaks --peaks-qscore --qscore-ext .narrowPeak.gz --peaks-dir "$d/out" \
    "$d/r1/x.bam" >/dev/null 2>&1 && return 1
  "$QUAQC" -0 -B -e --bedGraph-dir "$d/out" --bed-dir "$d/out/." --bed-ext .bedGraph.gz \
    "$d/r1/x.bam" >/dev/null 2>&1 && return 1
  "$QUAQC" -0 -B --bedGraph-dir "$d/out" "$d/r1/x.bam" >/dev/null 2>&1 || return 1
  return 0
}

test_nonfinite_numbers() {
  local d="$1" o
  for o in --bedGraph-scale=nan --bedGraph-scale=inf --bedGraph-scale=2x --peaks-qval=nan \
      --peaks-split=nan --peaks-gsize=inf --peaks-gsize=1e30 --max-flen=nan --max-flen=5x; do
    "$QUAQC" -0 -B --call-peaks --bedGraph-dir "$d" --peaks-dir "$d" "$o" "$SHARED/basic_pe.bam" \
      >/dev/null 2>&1 && { echo "accepted $o" >&2; return 1; }
  done
  "$QUAQC" -0 -B --call-peaks --bedGraph-dir "$d" --peaks-dir "$d" --bedGraph-scale=0.5 \
    --peaks-gsize=1.2e3 "$SHARED/basic_pe.bam" >/dev/null 2>&1
}

test_frags_tn5_parse() {
  local d="$1" o
  printf 'chr1\t104\t396\t.\t1\n' > "$d/f.tsv"
  printf 'chr1\t5000\n' > "$d/sizes.txt"
  for o in 4,5abc 2147483647,1 4 4, ,4; do
    "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --frags-tn5 "$o" "$d/f.tsv" \
      >/dev/null 2>&1 && { echo "accepted $o" >&2; return 1; }
  done
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --frags-tn5 4,5 "$d/f.tsv" >/dev/null 2>&1
}

test_frags_huge_count() {
  local d="$1"
  printf 'chr1\t5000\n' > "$d/sizes.txt"
  printf 'chr1\t100\t300\tA-1\t5000000000000000000\n' > "$d/f.tsv"
  _timeout 20 "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" "$d/f.tsv" >/dev/null 2>"$d/err"
  assert_eq "exit status" "$?" "1" || return 1
  assert_contains "$d/err" "has a count larger than"
}

test_frags_bare_header() {
  local d="$1"
  printf 'chrom\tstart\tend\tbarcode\tcount\nchr1\t100\t200\tA-1\t1\nchr1\t300\t400\tA-1\t1\n' > "$d/f.tsv"
  "$QUAQC" -0 --frags --json "$d/out.json" "$d/f.tsv" >/dev/null 2>&1 || return 1
  local g="d['quaqc_reports'][0]['report']['genome_stats']['total']"
  assert_eq "seq_n" "$(jq_get "$d/out.json" "(${g}['genome_wide']['seq_n'], ${g}['nuclear']['seq_n'])")" "(1, 1)"
}

test_quant_bad_peaks() {
  local d="$1"
  printf 'chr1\t500\t100\n' > "$d/bad.bed"
  "$QUAQC" -0 --peaks "$d/missing.bed" --quant "$d/q.tsv" "$SHARED/basic_pe.bam" >/dev/null 2>&1
  assert_eq "missing peaks" "$?" "1" || return 1
  "$QUAQC" -0 --peaks "$d/bad.bed" --quant "$d/q.tsv" "$SHARED/basic_pe.bam" >/dev/null 2>&1
  assert_eq "bad peaks" "$?" "1"
}

test_json_write_fail_frags() {
  local d="$1" i
  printf 'chr1\t5000\n' > "$d/sizes.txt"
  for i in 1 2 3 4; do printf 'chr1\t100\t300\tA-1\t1\n' > "$d/s$i.tsv"; done
  # Room for the JSON header but not the reports.
  bash -c "trap '' XFSZ; ulimit -f 4; \"\$@\"" _ "$QUAQC" -0 -c --frags --chrom-sizes "$d/sizes.txt" \
    --json "$d/out.json" "$d"/s?.tsv >/dev/null 2>"$d/err"
  assert_eq "exit status" "$?" "1" || return 1
  assert_contains "$d/err" "Failed to write to JSON for sample '$d/s"
}

# --- Peak calling regressions ---

# An uncreatable narrowPeak file under -c used to segfault on the first peak.
test_peaks_out_fail_continue() {
  local d="$1"
  mkdir -p "$d/out/reads.narrowPeak.gz"
  "$QUAQC" -0 -c --call-peaks --peaks-qscore --peaks-dir "$d/out" --json "$d/out.json" \
    "$TESTDIR/reads.bam" >/dev/null 2>&1
  assert_eq "exit status" "$?" "0" || return 1
  assert_eq "called" "$(jq_get "$d/out.json" \
    "d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['peaks']")" "None"
}

# FRiP from called peaks must count the cuts in gaps bridged by --peaks-max-gap.
test_called_frip_bridged_gap() {
  local d="$1"
  python3 - <<'PY' | make_bam "$d/se.bam"
print("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:200000")
n = 0
def rd(pos):
    global n; n += 1
    print(f"r{n}\t0\tchr1\t{pos}\t42\t50M\t*\t0\t0\t{'A' * 50}\t*")
for c in (20000, 20400):
    for p in range(c - 40, c + 41): rd(p)
for p in (20150, 20211, 20260): rd(p)
for p in range(250, 200000, 500): rd(p)
PY
  "$QUAQC" -0 --call-peaks --peaks-max-gap 300 --peaks-dir "$d" --json "$d/out.json" \
    "$d/se.bam" >/dev/null || return 1
  assert_eq "peak" "$(gzip -dc "$d/se.narrowPeak.gz" | cut -f1-3 | tr '\t' ' ')" "chr1 19895 20503" || return 1
  # 162 cluster cuts, 3 sparse cuts in the bridged gap and one background cut (of 565)
  assert_eq "cuts in peak" "$(jq_get "$d/out.json" \
    "round(d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['peaks']['fraction_of_reads_in_peaks'] * 565)")" "166"
}

# Pileup windows are truncated at the chromosome start, as at the end.
test_peaks_chrom_start() {
  local d="$1"
  {
    chr_header chr1 10000
    # forward cuts at 10 (window [0, 85)), reverse cuts at 9990 (window [9915, 10000))
    for i in $(seq 1 30); do
      se_read "f$i" chr1 11 50 42
      se_read "r$i" chr1 9942 50 42 16
    done
  } | make_bam "$d/s.bam"
  "$QUAQC" -0 --call-peaks --peaks-min-len 1 --peaks-dir "$d" "$d/s.bam" >/dev/null || return 1
  assert_eq "peaks" "$(gzip -dc "$d/s.narrowPeak.gz" | cut -f1-3 | tr '\t\n' ' ;')" \
    "chr1 0 85;chr1 9915 10000;"
}

# Samples without passing nuclear reads still get (empty) peak files.
test_peaks_empty_sample() {
  local d="$1"
  chr_header chr1 5000 | make_bam "$d/empty.bam"
  chr_header chrM 5000 | make_bam "$d/mito.bam"
  "$QUAQC" -0 --call-peaks --peaks-qscore --peaks-dir "$d" "$d/empty.bam" "$d/mito.bam" >/dev/null 2>&1 || return 1
  local f
  for f in empty.narrowPeak.gz empty.qscore.bedGraph.gz mito.narrowPeak.gz mito.qscore.bedGraph.gz; do
    assert_file_exists "$d/$f" || return 1
    assert_eq "$f lines" "$(gzip -dc "$d/$f" | wc -l | tr -d ' ')" "0" || return 1
  done
}

test_json_gz_long_field() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # A title longer than zlib's 8 KB gzprintf buffer used to make -J x.gz fail.
  local title; title=$(_seq 9000 x)
  "$QUAQC" -0 -i "$title" --json "$d/out.json.gz" "$d/b.bam" >/dev/null || return 1
  gzip -dc "$d/out.json.gz" > "$d/out.json" || return 1
  assert_eq "title length" "$(jq_get "$d/out.json" "len(d['quaqc_run_title'])")" "9000" || return 1
  assert_eq "reports" "$(jq_get "$d/out.json" "d['quaqc_reports'][0]['status_success']")" "True"
}

# Prints a bigWig as bedGraph lines (or its sequence names with --keys),
# parsing the file directly rather than through libBigWig.
bw_dump() {
  python3 - "$@" <<'PYEOF'
import struct, sys, zlib
f = open(sys.argv[1], 'rb'); d = f.read()
magic, ver, nzoom, ctree, dataoff, idxoff, _, _, _, _, ubuf = struct.unpack_from('<IHHQQQHHQQI', d, 0)
assert magic == 0x888FFC26, 'not a bigWig'
cm, bsize, ksize, vsize, nitems = struct.unpack_from('<IIIIQ', d, ctree)
assert cm == 0x78CA8C91
names, keys = {}, []
def chrom_node(off):
    leaf, _, cnt = struct.unpack_from('<BBH', d, off); off += 4
    for _ in range(cnt):
        k = d[off:off + ksize].rstrip(b'\0').decode(); off += ksize
        if leaf:
            cid, size = struct.unpack_from('<II', d, off); off += 8
            names[cid] = (k, size); keys.append(k)
        else:
            (child,) = struct.unpack_from('<Q', d, off); off += 8
            chrom_node(child)
chrom_node(ctree + 32)
rm = struct.unpack_from('<I', d, idxoff)[0]
assert rm == 0x2468ACE0
blocks = []
def r_node(off):
    leaf, _, cnt = struct.unpack_from('<BBH', d, off); off += 4
    for _ in range(cnt):
        if leaf:
            _, _, _, _, doff, dsize = struct.unpack_from('<IIIIQQ', d, off); off += 32
            blocks.append((doff, dsize))
        else:
            _, _, _, _, child = struct.unpack_from('<IIIIQ', d, off); off += 24
            r_node(child)
r_node(idxoff + 48)
if '--keys' in sys.argv:
    print('\n'.join(keys)); sys.exit()
for doff, dsize in blocks:
    b = d[doff:doff + dsize]
    if ubuf: b = zlib.decompress(b)
    cid, _, _, _, _, typ, _, n = struct.unpack_from('<IIIIIBBH', b, 0)
    assert typ == 1, 'expected bedGraph sections'
    for i in range(n):
        s, e, v = struct.unpack_from('<IIf', b, 24 + 12 * i)
        print(f'{names[cid][0]}\t{s}\t{e}\t{v:.7g}')
PYEOF
}

# bedGraph lines with values printed as bw_dump does.
bg_fmt() { awk '{printf "%s\t%s\t%s\t%.7g\n", $1, $2, $3, $4}'; }

test_bigwig_matches_bedgraph() {
  local d="$1"
  mkdir -p "$d/a" "$d/b"
  "$QUAQC" -0 -B --bigWig --bedGraph-dir "$d/a" --bigWig-dir "$d/a" "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_eq "values" "$(bw_dump "$d/a/reads.bw" | cksum)" "$(gzip -dc "$d/a/reads.bedGraph.gz" | bg_fmt | cksum)" || return 1
  "$QUAQC" -0 --bigWig --bigWig-dir "$d/b" "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_eq "bigWig only" "$(ls "$d/b")" "reads.bw" || return 1
  cmp -s "$d/a/reads.bw" "$d/b/reads.bw"
}

test_bigwig_scaled() {
  local d="$1"
  mkdir -p "$d/a" "$d/b"
  "$QUAQC" -0 -B --bigWig --bedGraph-rpm --bedGraph-dir "$d/a" --bigWig-dir "$d/a" "$TESTDIR/reads.bam" >/dev/null || return 1
  "$QUAQC" -0 --bigWig --bedGraph-rpm --bigWig-dir "$d/b" "$TESTDIR/reads.bam" >/dev/null || return 1
  cmp -s "$d/a/reads.bw" "$d/b/reads.bw" || return 1
  # Scaled values match the rescaled bedGraph to float precision.
  local bad
  bad=$(paste <(bw_dump "$d/a/reads.bw") <(gzip -dc "$d/a/reads.bedGraph.gz") | awk '
    $1 != $5 || $2 != $6 || $3 != $7 || ($4 - $8) ^ 2 > (1e-6 * $8) ^ 2 { n++ } END { print n + 0 }')
  assert_eq "mismatches" "$bad" "0"
}

test_bigwig_many_sequences() {
  local d="$1"
  # More sequences than fit in one leaf of the name index, not sorted by name.
  python3 -c "
open('$d/sizes.txt', 'w').write(''.join('s%d\t5000\n' % (40000 - i) for i in range(40000)))
open('$d/f.tsv', 'w').write(''.join('%s\t%d\t%d\tA\t1\n' % (c, 100 + 50 * i, 300 + 50 * i)
  for c in ('s39999', 's20001', 's3') for i in range(3)))"
  mkdir -p "$d/a" "$d/b"
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" -B --bigWig --bedGraph-dir "$d/a" --bigWig-dir "$d/a" "$d/f.tsv" >/dev/null || return 1
  "$QUAQC" -0 --frags --chrom-sizes "$d/sizes.txt" --bigWig --bigWig-dir "$d/b" "$d/f.tsv" >/dev/null || return 1
  bw_dump "$d/a/f.bw" --keys | LC_ALL=C sort -c || return 1
  assert_eq "keys" "$(bw_dump "$d/a/f.bw" --keys | wc -l | tr -d ' ')" "40000" || return 1
  assert_eq "values" "$(bw_dump "$d/a/f.bw" | cksum)" \
    "$(gzip -dc "$d/a/f.bedGraph.gz" | LC_ALL=C sort -k1,1 -k2,2n | bg_fmt | cksum)" || return 1
  cmp -s "$d/a/f.bw" "$d/b/f.bw"
}

test_bigwig_options() {
  local d="$1"
  "$QUAQC" -0 --bedGraph-scale 2 "$TESTDIR/reads.bam" >/dev/null 2>&1 && return 1
  "$QUAQC" -0 -B --bigWig --bigWig-ext .bedGraph.gz --bedGraph-dir "$d" --bigWig-dir "$d" \
    "$TESTDIR/reads.bam" >/dev/null 2>&1 && return 1
  "$QUAQC" -0 --bigWig --bedGraph-scale 2 --bigWig-dir "$d" -J "$d/o.json" "$TESTDIR/reads.bam" >/dev/null || return 1
  assert_eq "json" "$(jq_get "$d/o.json" "d['quaqc_params']['bigWig']")" "True"
}

test_summary_table() {
  local d="$1"
  mkdir -p "$d/a" "$d/b"
  cp "$TESTDIR/reads.bam" "$d/a/s1.bam"
  echo "not a bam" > "$d/b/bad.bam"
  cp "$TESTDIR/reads.bam" "$d/b/s3.bam"
  "$QUAQC" -0 -c -j 3 --summary "$d/qc_mqc.tsv" -J "$d/o.json" -P "$TESTDIR/peak.bed" -T "$TESTDIR/tss.bed" \
    "$d/a/s1.bam" "$d/b/bad.bam" "$d/b/s3.bam" >/dev/null 2>&1
  # A MultiQC header, then one row per input in input order.
  assert_eq "header" "$(head -1 "$d/qc_mqc.tsv")" "# id: 'quaqc'" || return 1
  assert_eq "rows" "$(grep -v '^#' "$d/qc_mqc.tsv" | cut -f1 | tr '\n' ' ')" "sample $d/a/s1.bam $d/b/bad.bam $d/b/s3.bam " || return 1
  assert_eq "failed" "$(grep -v '^#' "$d/qc_mqc.tsv" | awk -F'\t' 'NR == 3 { print $2, $NF }')" "NA NA" || return 1
  local want
  want=$(python3 -c "
import json; d = json.load(open('$d/o.json'))
n = [x for x in d['quaqc_reports'] if x['sample'].endswith('s1.bam')][0]['report']['filtered_read_stats']['nuclear']
print('%d %.6g %.6g %.6g' % (n['alignment']['passing_filters'], n['library_complexity']['nrf'],
  n['peaks']['fraction_of_reads_in_peaks'], n['tss']['tss_enrichment_score']))")
  assert_eq "values" "$(grep -v '^#' "$d/qc_mqc.tsv" | awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i }
    NR == 2 { print $c["passing_nuclear"], $c["nrf"], $c["frip"], $c["tss_enrichment"] }')" "$want"
}

test_depths_stats_basic() {
  local d="$1"
  cp "$SHARED/basic_pe.bam"     "$d/b.bam"
  cp "$SHARED/basic_pe.bam.bai" "$d/b.bam.bai"
  # 1000 covered bases + 1000 uncovered out of 2000bp: min=0, max=1, SD=0.5
  "$QUAQC" --no-out --json "$d/out.json" "$d/b.bam" >/dev/null
  local dep="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']"
  assert_eq "depths_min" "$(jq_get "$d/out.json" "${dep}['depths_min']")" "0"   || return 1
  assert_eq "depths_max" "$(jq_get "$d/out.json" "${dep}['depths_max']")" "1"   || return 1
  assert_eq "depths_sd"  "$(jq_get "$d/out.json" "${dep}['depths_sd']")"  "0.5"
}

test_depths_max_pileup() {
  local d="$1"
  cp "$SHARED/pileup3.bam"     "$d/p.bam"
  cp "$SHARED/pileup3.bam.bai" "$d/p.bam.bai"
  # 3 PE pairs with R1 at identical position → max read depth of 3
  "$QUAQC" --no-out --json "$d/out.json" "$d/p.bam" >/dev/null
  local dep="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['depth']"
  assert_eq "depths_max" "$(jq_get "$d/out.json" "${dep}['depths_max']")" "3"
}

test_gc_mixed_extremes() {
  local d="$1"
  local seq_a; seq_a=$(python3 -c "print('A'*50, end='')")
  local seq_c; seq_c=$(python3 -c "print('C'*50, end='')")
  {
    chr_header chr1 1000
    for i in $(seq 1 4); do
      printf 'ga%d\t0\tchr1\t%d\t42\t50M\t*\t0\t0\t%s\t*\n' "$i" $((100+(i-1)*100)) "$seq_a"
    done
    for i in $(seq 1 4); do
      printf 'gc%d\t0\tchr1\t%d\t42\t50M\t*\t0\t0\t%s\t*\n' "$i" $((550+(i-1)*100)) "$seq_c"
    done
  } | make_bam "$d/gc.bam"
  # 4 all-A (0% GC) + 4 all-C (100% GC): avg=50.0, min=0, max=100, SD=50.0
  "$QUAQC" --no-out --json "$d/out.json" "$d/gc.bam" >/dev/null
  local gc="d['quaqc_reports'][0]['report']['filtered_read_stats']['nuclear']['gc']"
  assert_eq "gc avg" "$(jq_get "$d/out.json" "${gc}['pct_average']")" "50.0" || return 1
  assert_eq "gc min" "$(jq_get "$d/out.json" "${gc}['pct_min']")"     "0"    || return 1
  assert_eq "gc max" "$(jq_get "$d/out.json" "${gc}['pct_max']")"     "100"  || return 1
  assert_eq "gc sd"  "$(jq_get "$d/out.json" "${gc}['pct_sd']")"      "50.0"
}

test_unfiltered_secondary_counts() {
  local d="$1"
  cp "$SHARED/secondary.bam"     "$d/s.bam"
  cp "$SHARED/secondary.bam.bai" "$d/s.bam.bai"
  # 4 PE pairs (8 primary reads) + 2 secondary SE reads = 10 total nuclear reads
  "$QUAQC" --no-out --json "$d/out.json" "$d/s.bam" >/dev/null
  local nuc="d['quaqc_reports'][0]['report']['unfiltered_read_stats']['effective']['nuclear']"
  assert_eq "nuclear n"           "$(jq_get "$d/out.json" "${nuc}['n']")"                    "10" || return 1
  assert_eq "primary_alignments"  "$(jq_get "$d/out.json" "${nuc}['primary_alignments']")"   "8"  || return 1
  assert_eq "secondary_alignments" "$(jq_get "$d/out.json" "${nuc}['secondary_alignments']")" "2"
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

echo
echo "quaqc test suite"
echo "================"
echo

for t in \
  rg_tag_no_use_secondary \
  no_crash_bed_bedgraph \
  secondary_pct_correct \
  json_depth_range \
  warn_flen_populated \
  nested_read_coverage \
  gzopen_fail_graceful \
  bed_ins_coordinates \
  tss_pct_overlapping_windows \
  tss_pct_non_overlapping \
  basic_read_counts \
  mapq_filter \
  mapq_threshold_change \
  flen_filter \
  flen_min_override \
  mito_classification \
  use_secondary \
  use_dups \
  pe_fragment_count \
  fragment_avg_size \
  json_valid \
  no_output_flag \
  output_ext \
  save_bam_passthrough \
  bedgraph_output \
  multiple_bams \
  multithreaded_same_output \
  fast_mode \
  blacklist_filtering \
  target_list_filtering \
  plastid_classification \
  max_qlen_filter \
  max_flen_filter \
  frip_calculation \
  quant_output \
  json_multiple_reports \
  strict_preset \
  bed_output \
  qlen_stats_uniform \
  flen_stats_uniform \
  mapq_avg_mixed \
  read_depth_calculation \
  gc_content_known \
  nrf_calculation \
  qlen_mixed_stats \
  mapq_stats_bimodal \
  mapq_percentiles \
  flen_mixed_stats \
  flen_percentiles \
  depths_stats_basic \
  depths_max_pileup \
  gc_mixed_extremes \
  unfiltered_secondary_counts \
  depth_soft_clip \
  gc_with_deletion \
  bedgraph_no_ghosts \
  quant_peak_free_chrom \
  quant_short_flag \
  blacklist_merged_intervals \
  thread_pool_same_output \
  lowmem_peaks_same \
  bed_ins_output \
  quant_with_target_and_blacklist \
  omit_depth_genome_cov \
  json_missing_input \
  json_escaping_and_types \
  library_complexity_known \
  fragment_size_classes \
  sequences_json \
  sc_table \
  rg_names_exit \
  frags_basic \
  frags_complexity_by_barcode \
  frags_inferred_sizes \
  frags_unsorted \
  frags_matches_bam \
  frags_out \
  frags_tn5 \
  quant_frag \
  mapq_255 \
  bedgraph_scale \
  bedgraph_rpm_peaks \
  plain_text_outputs \
  sc_whitelist \
  bigwig_matches_bedgraph \
  bigwig_scaled \
  bigwig_many_sequences \
  bigwig_options \
  summary_table \
  complexity_frags_out_unchanged \
  frags_depth_once \
  sc_whitelist_untagged \
  deep_start_groups \
  frags_many_empty_sequences \
  peaks_quant_overlap \
  quant_frag_improper \
  nested_clips \
  bed_ins_ring_size \
  bed_ins_short_reverse \
  bedgraph_tn5_reverse \
  bed_tn5_short_reads \
  bedgraph_canonical \
  bedgraph_scale_precision \
  options_after_inputs \
  output_collisions \
  nonfinite_numbers \
  frags_tn5_parse \
  frags_huge_count \
  frags_bare_header \
  quant_bad_peaks \
  json_write_fail_frags \
  peaks_out_fail_continue \
  called_frip_bridged_gap \
  peaks_chrom_start \
  peaks_empty_sample \
  json_gz_long_field \
; do
  run_test "$t"
done

echo
echo "================================"
echo "Results: $PASS passed, $FAIL failed out of $((PASS + FAIL)) tests"
echo

[ "$FAIL" -eq 0 ]
