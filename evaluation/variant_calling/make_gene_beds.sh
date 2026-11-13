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
#   ./make_gene_beds.sh <genomic.gff.gz> <accession_to_chr.tsv> <out_dir>
#
# Writes <out_dir>/genes.sorted.bed (protein-coding genes) and <out_dir>/cds.bed (merged CDS)
# from the RefSeq annotation of GCF_009914755.1, with contigs renamed to chr names.
#
# Requirements: python3  bedtools
set -euo pipefail
[[ $# -eq 3 ]] || { sed -n '/^# Usage/,/^# Requirements/p' "$0" | sed 's/^# \{0,2\}//'; exit 1; }
GFF=$1; MAP=$2; OUT=$3
mkdir -p "$OUT"

python3 - "$GFF" "$MAP" "$OUT" <<'PY'
import gzip, re, sys
gff, mapfile, out = sys.argv[1:4]
acc2chr = {}
for line in open(mapfile):
    f = line.split()
    if len(f) >= 2:
        acc2chr[f[0]] = f[1]
genes, cds = [], []
with gzip.open(gff, "rt", errors="ignore") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        c = acc2chr.get(f[0])
        if c is None:
            continue
        if f[2] == "gene" and "gene_biotype=protein_coding" in f[8]:
            m = re.search(r"Name=([^;]+)", f[8])
            genes.append((c, int(f[3]) - 1, int(f[4]), m.group(1) if m else "."))
        elif f[2] == "CDS":
            cds.append((c, int(f[3]) - 1, int(f[4])))
genes.sort(key=lambda g: (g[0], g[1]))
cds.sort()
with open(f"{out}/protein_coding_genes.bed", "w") as o:
    for c, s, e, n in genes:
        o.write(f"{c}\t{s}\t{e}\t{n}\n")
with open(f"{out}/cds_raw.bed", "w") as o:
    for c, s, e in cds:
        o.write(f"{c}\t{s}\t{e}\n")
print(f"protein-coding genes: {len(genes)}, CDS records: {len(cds)}")
PY
bedtools sort -i "$OUT/protein_coding_genes.bed" > "$OUT/genes.sorted.bed"
bedtools merge -i "$OUT/cds_raw.bed" > "$OUT/cds.bed"
awk '{s += $3 - $2} END {printf "genes.sorted.bed: %d genes, %.1f Mbp\n", NR, s / 1e6}' "$OUT/genes.sorted.bed"
awk '{s += $3 - $2} END {printf "cds.bed: %d intervals, %.1f Mbp\n", NR, s / 1e6}' "$OUT/cds.bed"
