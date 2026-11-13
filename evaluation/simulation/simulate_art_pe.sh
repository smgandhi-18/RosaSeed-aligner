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
#   ./simulate_art_pe.sh -r <genomic.fna> -v <truth.vcf.gz> -m <accession_to_chr.tsv> -o <out_dir> [-j jobs]
#
#   -r  T2T-CHM13v2.0 reference with RefSeq accession names (24 contigs, indexed with samtools faidx)
#   -v  GIAB HG002-T2T-Q100 v1.1 small-variant VCF (chr names)
#   -m  accession to chr name table (../variant_calling/accession_to_chr.tsv)
#   -o  output directory
#   -j  ART jobs run in parallel (default 6)
#
# Writes <out_dir>/hg002_art_2x150_5x_R1.fq.gz, _R2.fq.gz and _truth.sam.gz (the true CHM13
# alignment of every read, in R1/R2 order) and hg002_art_2x150_5x.md5.
#
# Requirements: bcftools 1.22  samtools  art_illumina 2.5.8  python3  pigz  openssl
set -euo pipefail
NJ=6
usage(){ sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
while getopts ":r:v:m:o:j:h" opt; do
  case $opt in
    r) R=$OPTARG ;; v) V=$OPTARG ;; m) MAP=$OPTARG ;; o) D=$OPTARG ;; j) NJ=$OPTARG ;;
    *) usage ;;
  esac
done
[[ -n ${R:-} && -n ${V:-} && -n ${MAP:-} && -n ${D:-} ]] || usage
S="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R=$(readlink -f "$R"); V=$(readlink -f "$V"); MAP=$(readlink -f "$MAP")
mkdir -p "$D/prep" "$D/jobs" "$D/tmp"; D=$(readlink -f "$D")
OUTP=$D/hg002_art_2x150_5x
log(){ echo "$(date '+%F %T') $*"; }

cd "$D/prep"
if [[ ! -s h2.fa.fai ]]; then
  log "building HG002 haplotypes"
  awk '{print $2 "\t" $1}' "$MAP" > rename.map
  bcftools norm -m -any "$V" -Ou 2> norm.log | bcftools view -e 'ALT="*"' -Ou | bcftools view -i 'strlen(REF)<50 && strlen(ALT)<50' -Ou \
    | bcftools annotate --rename-chrs rename.map -Oz -o hg002_q100_small_nc.vcf.gz
  bcftools index -t -f hg002_q100_small_nc.vcf.gz
  for h in 1 2; do
    bcftools consensus -H $h -f "$R" -c h$h.chain hg002_q100_small_nc.vcf.gz > h$h.fa.tmp 2> h$h.consensus.log
    bad=$(grep -v '^>' h$h.fa.tmp | tr -d 'ACGTacgt\n' | wc -c)
    [[ $bad -eq 0 ]] || { log "haplotype $h contains $bad characters other than A/C/G/T"; exit 1; }
    mv h$h.fa.tmp h$h.fa; samtools faidx h$h.fa
  done
fi

mapfile -t C < <(cut -f1 "$R.fai")
: > "$D/jobs.txt"
for i in "${!C[@]}"; do c=${C[$i]}; len=$(awk -v c="$c" '$1==c{print $2}' "$R.fai")
  echo "h1 $c $((101 + i)) $len" >> "$D/jobs.txt"
  [[ $i -lt 22 ]] && echo "h2 $c $((201 + i)) $len" >> "$D/jobs.txt"
done

job(){
  local hap=$1 c=$2 seed=$3 J=${D:?}/jobs/${1}_$2
  [[ -e $J/DONE ]] && return 0
  rm -rf "${J:?}"; mkdir -p "$J/art"
  samtools faidx "$D/prep/$hap.fa" "$c" > "$J/hapref.fa"
  samtools faidx "$R" "$c" > "$J/chm13ref.fa"
  (cd "$J/art" && art_illumina -ss HSXt -p -l 150 -f 2.5 -m 450 -s 50 -sam -na -rs "$seed" -i ../hapref.fa -o art > art.log 2>&1)
  python3 -I "$S/art_pe_convert.py" "$J/art/art" "$D/prep/$hap.chain" "$J/chm13ref.fa" "$hap" "$c" "$J" > "$J/stats.tsv"
  rm -rf "${J:?}/art" "${J:?}/hapref.fa" "${J:?}/chm13ref.fa"
  touch "$J/DONE"; log "done $(cat "$J/stats.tsv")"; }
export -f job log; export D R S
log "ART jobs ($(wc -l < "$D/jobs.txt") total, $NJ at a time)"
sort -k4,4nr "$D/jobs.txt" | awk '{print $1, $2, $3}' | xargs -P "$NJ" -L 1 bash -c 'job "$@"' _
nd=$(ls "$D"/jobs/*/DONE | wc -l); [[ $nd -eq $(wc -l < "$D/jobs.txt") ]] || { log "only $nd jobs done"; exit 1; }
cat "$D"/jobs/*/stats.tsv > "$D/job_stats.tsv"

openssl enc -aes-256-ctr -pass pass:rosaseed-hg002-art -nosalt -pbkdf2 < /dev/zero 2>/dev/null | head -c 1048576 > "$D/prep/random_source.bin" || true
[[ $(stat -c %s "$D/prep/random_source.bin") -eq 1048576 ]] || { log "random source not written"; exit 1; }
HDR=$D/tmp/truth_header.sam
{ printf '@HD\tVN:1.6\tSO:unsorted\n'
  awk '{printf "@SQ\tSN:%s\tLN:%s\n", $1, $2}' "$R.fai"
  printf '@PG\tID:art\tPN:ART_Illumina\tVN:2.5.8\tCL:art_illumina -ss HSXt -p -l 150 -f 2.5 -m 450 -s 50 -sam -na -rs <seed> (per haplotype x contig)\n'
  printf '@PG\tID:truth\tPN:art_pe_convert.py\tPP:art\tDS:ART alignment on the HG002 haplotype composed with the bcftools consensus chain -> true CHM13 alignment\n'
  printf '@CO\tTrue alignments of hg002_art_2x150_5x_R1/R2.fq.gz in the same order (line 2k-1 = R1 record k, line 2k = R2 record k). MAPQ 255 = not applicable.\n'
  printf '@CO\tNM:i edit distance to CHM13; HP:i haplotype (1 or 2); XP:i, XC:Z ART position and CIGAR on that haplotype.\n'; } > "$HDR"
US=$(printf '\037')
log "shuffling and writing reads and truth"
for f in "$D"/jobs/*/pairs.tsv.gz; do zcat "$f"; done \
  | LC_ALL=C sort -R --random-source="$D/prep/random_source.bin" -S 16G --parallel="$NJ" -T "$D/tmp" --compress-program=gzip \
  | awk -F'\t' -v us="$US" -v r1="pigz -p 2 > '${OUTP}_R1.fq.gz'" -v r2="pigz -p 2 > '${OUTP}_R2.fq.gz'" \
        -v ts="cat '$HDR' - | pigz -p 2 > '${OUTP}_truth.sam.gz'" \
    '{ print "@"$1"\n"$2"\n+\n"$3 | r1; print "@"$1"\n"$4"\n+\n"$5 | r2
       a = $6; b = $7; gsub(us, "\t", a); gsub(us, "\t", b); print a"\n"b | ts }
     END { close(r1); close(r2); close(ts) }'
( cd "$D" && b=$(basename "$OUTP") && md5sum "${b}_R1.fq.gz" "${b}_R2.fq.gz" "${b}_truth.sam.gz" > "$b.md5" )
rm -rf "${D:?}/tmp"
log "finished: $(awk '{p += $3} END {print p}' "$D/job_stats.tsv") pairs"
