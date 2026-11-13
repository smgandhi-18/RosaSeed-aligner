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
#   ./run_deepvariant.sh <ref_chrnames.fna> <in.chr.bam> <out_dir> [shards]
#
# DeepVariant 1.10.0 (Docker image google/deepvariant:1.10.0), WGS model, sample HG002.
# Writes <out_dir>/<bam name>.vcf.gz and .g.vcf.gz.
#
# Requirements: docker
set -euo pipefail
[[ $# -ge 3 ]] || { sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
REF=$(readlink -f "$1"); BAM=$(readlink -f "$2"); OUT=$3; SH=${4:-24}
mkdir -p "$OUT/logs" "$OUT/intermediate"; OUT=$(readlink -f "$OUT")
N=$(basename "$BAM" .bam); N=${N%.chr}
docker run --rm --shm-size=16g \
  -v "$(dirname "$REF")":/ref -v "$(dirname "$BAM")":/bam -v "$OUT":/out \
  google/deepvariant:1.10.0 /opt/deepvariant/bin/run_deepvariant \
    --model_type=WGS \
    --ref="/ref/$(basename "$REF")" \
    --reads="/bam/$(basename "$BAM")" \
    --sample_name=HG002 \
    --output_vcf="/out/$N.vcf.gz" \
    --output_gvcf="/out/$N.g.vcf.gz" \
    --num_shards="$SH" \
    --logging_dir=/out/logs \
    --intermediate_results_dir=/out/intermediate
rm -rf "$OUT/intermediate"
