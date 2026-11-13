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
#   <aligner> mem ... | ./sam_to_chr_bam.sh - <accession_to_chr.tsv> <out.chr.bam> [threads]
#   ./sam_to_chr_bam.sh <in.sam|in.bam> <accession_to_chr.tsv> <out.chr.bam> [threads]
#
# Sorts the alignments, renames the contigs from RefSeq accessions to chr names (for DeepVariant
# and hap.py with the GIAB truth set) and indexes the BAM.
#
# Requirements: samtools  python3
set -euo pipefail
[[ $# -ge 3 ]] || { sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
IN=$1; MAP=$2; OUT=$3; T=${4:-8}
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP=$(mktemp -d "$(dirname "$OUT")/sortXXXXXX")
trap 'rm -rf "$TMP"' EXIT
samtools sort -@ "$T" -m 2G -T "$TMP/s" -o "$TMP/acc.bam" "$IN"
python3 "$HERE/make_chr_header.py" "$MAP" "$TMP/acc.bam" "$TMP/hdr.sam"
samtools reheader "$TMP/hdr.sam" "$TMP/acc.bam" > "$OUT"
samtools index -@ "$T" "$OUT"
n=$(samtools view -H "$OUT" | grep -c '^@SQ.*SN:chr' || true)
[[ ${n:-0} -gt 0 ]] || { echo "no chr-named contigs in $OUT" >&2; exit 1; }
echo "$OUT: $n chr-named contigs"
