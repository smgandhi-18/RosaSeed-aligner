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
#   ./sample_pairs.sh <out_dir> <seed> <p> <R1.fq.gz:R2.fq.gz> [<R1.fq.gz:R2.fq.gz> ...]
#
# Draws three disjoint random samples of read pairs. Each pair draws one number r from mawk's
# generator (seeded with seed + chunk number) and goes to sample 1 if r < p, 2 if r < 2p, 3 if r < 3p.
# The paper used seed 20261023 and p = 10000000 / 218962794 on the 17 HG002 chunk pairs (mawk 1.3.4).
#
# Requirements: mawk  zcat  paste  xargs
set -euo pipefail
[[ $# -ge 4 ]] || { sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
OUT=$1; SEED=$2; P=$3; shift 3
mkdir -p "$OUT/tmp"
one(){ local i=$1 r1=${2%%:*} r2=${2#*:}
  paste <(zcat "$r1" | paste - - - -) <(zcat "$r2" | paste - - - -) \
  | mawk -F'\t' -v seed=$((SEED + i)) -v p="$P" -v o="$OUT/tmp/c$(printf %02d $i)" '
      BEGIN { srand(seed) }
      { r = rand(); s = (r < p) ? 1 : (r < 2 * p) ? 2 : (r < 3 * p) ? 3 : 0
        if (s) { print $1 "\n" $2 "\n" $3 "\n" $4 > (o "_s" s "_R1.fq"); print $5 "\n" $6 "\n" $7 "\n" $8 > (o "_s" s "_R2.fq") } }'
}
export -f one; export OUT SEED P
i=0; for pair in "$@"; do i=$((i + 1)); printf '%s\0%s\0' "$i" "$pair"; done | xargs -0 -P 17 -n 2 bash -c 'one "$0" "$1"'
for s in 1 2 3; do for r in R1 R2; do
  parts=("$OUT"/tmp/c*_s${s}_${r}.fq)
  cat "${parts[@]}" > "$OUT/s${s}_${r}.fq"
done; done
rm -rf "${OUT:?}/tmp"
for s in 1 2 3; do
  n1=$(( $(wc -l < "$OUT/s${s}_R1.fq") / 4 )); n2=$(( $(wc -l < "$OUT/s${s}_R2.fq") / 4 ))
  h1=$(head -1 "$OUT/s${s}_R1.fq" | cut -d' ' -f1); h2=$(head -1 "$OUT/s${s}_R2.fq" | cut -d' ' -f1)
  t1=$(tail -4 "$OUT/s${s}_R1.fq" | head -1 | cut -d' ' -f1); t2=$(tail -4 "$OUT/s${s}_R2.fq" | head -1 | cut -d' ' -f1)
  echo "sample $s: R1 $n1 pairs, R2 $n2 pairs, first names $h1 / $h2, last names $t1 / $t2"
  [ "$n1" = "$n2" ] && [ "$h1" = "$h2" ] && [ "$t1" = "$t2" ] || { echo "pairing check failed for sample $s"; exit 1; }
done
echo "seed $SEED, p $P, mawk $(mawk -W version 2>&1 | head -1)"
