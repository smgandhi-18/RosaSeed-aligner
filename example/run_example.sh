#!/usr/bin/env bash
# =============================================================================
#                            The MIT License
#
#    RosaSeed (RosaSeed: Fast and Accurate Short Read Alignment Using a Configurable Seeding Strategy),
#    Copyright (C) 2026  University of Alberta, Gandhi Shyama.
#    Authors: Shyama Gandhi, Bruce F. Cockburn
#
#    Permission is hereby granted, free of charge, to any person obtaining
#    a copy of this software and associated documentation files (the
#    "Software"), to deal in the Software without restriction, including
#    without limitation the rights to use, copy, modify, merge, publish,
#    distribute, sublicense, and/or sell copies of the Software, and to
#    permit persons to whom the Software is furnished to do so, subject to
#    the following conditions:
#
#    The above copyright notice and this permission notice shall be
#    included in all copies or substantial portions of the Software.
#
#    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
#    EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#    MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
#    NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
#    BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
#    ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
#    CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#    SOFTWARE.
#
#    Contacts: Shyama Gandhi <smgandhi@ualberta.ca>
# =============================================================================
# Usage:
#   ./run_example.sh <bwa-mem3> [work_dir]
#
# Checks an installation of RosaSeed on human chromosome 21 (T2T-CHM13v2.0, NC_060945.1) with
# 10,000 simulated read pairs whose true positions are in their names. <bwa-mem3> is a binary built
# with PRESET=rosaseed. The script downloads chromosome 21 from NCBI (45 MB), builds the BWA-MEM3
# index and the RosaSeed 2-step index, aligns the reads and reports how many were placed within
# 50 bp of their true position. Everything is written to work_dir (default ./rosaseed_example),
# about 3.7 GB.
#
# Requirements: curl or wget, md5sum, awk, and those of the index builders
set -euo pipefail
[[ $# -ge 1 ]] || { sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
BIN=$(readlink -f "$1"); OUT=${2:-rosaseed_example}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; RS="$(cd "$HERE/.." && pwd)"
SEQ_MD5=760794bbbe965d4d1e3884bf09d1f306
URL='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_060945.1&rettype=fasta&retmode=text'
[[ -x $BIN ]] || { echo "not an executable: $BIN"; exit 1; }
mkdir -p "$OUT"; cd "$OUT"

echo "== 1/4 chromosome 21"
if [[ ! -s chr21.fa ]]; then
  if command -v curl > /dev/null; then curl -sSf -o chr21.fa.tmp "$URL"; else wget -q -O chr21.fa.tmp "$URL"; fi
  mv chr21.fa.tmp chr21.fa
fi
[[ $(grep -v '^>' chr21.fa | tr -d '\n' | tr a-z A-Z | md5sum | cut -c1-32) == "$SEQ_MD5" ]] \
  || { echo "chr21.fa is not the expected sequence; delete it and run again"; exit 1; }

echo "== 2/4 BWA-MEM3 index"
mkdir -p bm3
"$BIN" index -p bm3/chr21 chr21.fa > bm3/index.log 2>&1

echo "== 3/4 RosaSeed index (2-step, 14 nt jump table)"
"$RS/index-builder/2step/build_2step_pipeline.sh" -j 14 -o rs2step chr21.fa > rs2step.log 2>&1 \
  || { echo "index builder failed, see $OUT/rs2step.log"; exit 1; }

echo "== 4/4 alignment"
"$BIN" mem -t 4 -k 19 --rs-index rs2step/ --rs-cap 2000 bm3/chr21 \
    "$HERE/reads_R1.fq.gz" "$HERE/reads_R2.fq.gz" > example.sam 2> align.log
grep -q 'RosaSeed core index loaded successfully' align.log \
  || { echo "RosaSeed was not active: is $BIN built with PRESET=rosaseed? See $OUT/align.log"; exit 1; }

awk -F'\t' '
  /^@/ { next }
  int($2 / 256) % 2 || int($2 / 2048) % 2 { next }
  { n++
    if (int($2 / 4) % 2) { un++; next }
    split($1, f, ":"); m = int($2 / 64) % 2 ? 1 : 2
    span = f[2 + m]; strand = substr(span, length(span)); split(span, se, "-"); tpos = se[1]
    split(f[6], cl, ","); tclip = cl[m]
    lc = match($6, /^[0-9]+[SH]/) ? substr($6, 1, RLENGTH - 1) : 0
    rev = int($2 / 16) % 2; d = $4 - lc - (tpos - tclip); if (d < 0) d = -d
    good = ($3 == f[2] && rev == (strand == "-") && d <= 50); ok += good
    if ($5 > 0) { q++; qok += good } }
  END { printf "reads %d, mapped %d, placed within 50 bp of the true position %d (%.2f%%)\n",
               n, n - un, ok, 100 * ok / n
        printf "reads with MAPQ >= 1: %d, placed within 50 bp %d (%.2f%%)\n", q, qok, 100 * qok / q }' example.sam
echo "output: $OUT/example.sam"
