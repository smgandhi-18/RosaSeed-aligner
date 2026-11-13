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
#   ./run_happy.sh <truth.vcf.gz> <benchmark.bed> <ref_chrnames.fna> <query.vcf.gz> <out_prefix> [regions.bed] [threads]
#
# hap.py with the vcfeval engine against the GIAB HG002-T2T-Q100 v1.1 small-variant benchmark.
# regions.bed (genes.sorted.bed or cds.bed from make_gene_beds.sh) restricts the evaluation with -T;
# without it the whole benchmark region is evaluated.
#
# Requirements: hap.py (with rtg-tools for vcfeval)
set -euo pipefail
[[ $# -ge 5 ]] || { sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
TRUTH=$1; BENCH=$2; REF=$3; QUERY=$4; OUT=$5; REG=${6:-}; T=${7:-12}
mkdir -p "$(dirname "$OUT")"
HGREF="$REF" hap.py "$TRUTH" "$QUERY" -f "$BENCH" ${REG:+-T "$REG"} -r "$REF" -o "$OUT" \
    --engine=vcfeval --threads="$T"
