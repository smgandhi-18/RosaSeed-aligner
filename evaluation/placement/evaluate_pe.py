#!/usr/bin/env python3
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
# usage: evaluate_pe.py ALIGNER.sam|.bam|- [--expected-pairs N] [--strict 5] [--standard 50]
#                        [--label NAME] [--tsv OUT.tsv] [--pairs-out OUT.tsv.gz]
import argparse, gzip, sys
import pysam

MAPQ_CUTS = [0, 1, 10, 20, 30, 40, 50, 60]

ap = argparse.ArgumentParser()
ap.add_argument("sam")
ap.add_argument("--expected-pairs", type=int, default=None, help="pairs in the FASTQs; reads not in the file count as missing (FN)")
ap.add_argument("--strict", type=int, default=5)
ap.add_argument("--standard", type=int, default=50)
ap.add_argument("--label", default=None)
ap.add_argument("--tsv", default=None, help="also write every number as label/metric/value rows")
ap.add_argument("--pairs-out", default=None, help="also write one outcome line per pair; gzip if it ends in .gz")
a = ap.parse_args()

def nm_of(r):
    try:
        return r.get_tag("NM")
    except KeyError:
        return sum(n for op, n in (r.cigartuples or ()) if op in (1, 2, 8))

def lead_clip(r):
    c = r.cigartuples
    return c[0][1] if c and c[0][0] in (4, 5) else 0

class Acc:
    def __init__(self):
        self.total = self.unmapped = 0
        self.ok_s = self.ok_t = self.uok_s = self.uok_t = 0
        self.wrong_contig = self.wrong_strand = 0
        self.struct_n = self.struct_ok = self.sca_n = self.sca_ok = 0
        self.mq_n = [0] * len(MAPQ_CUTS); self.mq_bad_s = [0] * len(MAPQ_CUTS); self.mq_bad_t = [0] * len(MAPQ_CUTS)
        self.mq_bad_us = [0] * len(MAPQ_CUTS); self.mq_bad_ut = [0] * len(MAPQ_CUTS)

ALL, M1, M2 = Acc(), Acc(), Acc()
pair = {}
PC = {"strict": [0, 0, 0, 0], "std": [0, 0, 0, 0]}
PCU = {"strict": [0, 0, 0, 0], "std": [0, 0, 0, 0]}
proper = 0
po = None
if a.pairs_out:
    po = gzip.open(a.pairs_out, "wt", compresslevel=1) if a.pairs_out.endswith(".gz") else open(a.pairs_out, "w")

def code(mates, k):
    return "%x" % (mates[1][k] | mates[1][k + 1] << 1 | mates[2][k] << 2 | mates[2][k + 1] << 3)

af = pysam.AlignmentFile(a.sam, "r" if a.sam == "-" or a.sam.endswith(".sam") else "rb", check_sq=False)
for r in af.fetch(until_eof=True):
    if r.is_secondary or r.is_supplementary:
        continue
    f = r.query_name.split(":")
    try:
        m = 1 if r.is_read1 else 2
        span = f[1 + m]; strand = span[-1]; tpos = int(span[:-1].split("-")[0])
        tnm = int(f[4].split(",")[m - 1]); tclip = int(f[5].split(",")[m - 1]); contig = f[1]
    except (IndexError, ValueError):
        sys.exit(f"read name does not carry the simulation truth: {r.query_name}")
    ok_s = ok_t = uok_s = uok_t = False
    for A in (ALL, M1 if m == 1 else M2):
        A.total += 1
        if r.is_unmapped:
            A.unmapped += 1
            continue
        same = (r.reference_name == contig) and (r.is_reverse == (strand == "-"))
        d_raw = abs(r.reference_start + 1 - tpos)
        d_unc = abs(r.reference_start + 1 - lead_clip(r) - (tpos - tclip))
        ok_s = same and d_raw <= a.strict; ok_t = same and d_raw <= a.standard
        A.ok_s += ok_s; A.ok_t += ok_t
        uok_s = same and d_unc <= a.strict; uok_t = same and d_unc <= a.standard
        A.uok_s += uok_s; A.uok_t += uok_t
        A.wrong_contig += r.reference_name != contig
        A.wrong_strand += r.reference_name == contig and not same
        nm = nm_of(r)
        A.struct_n += 1; A.struct_ok += abs(tnm - nm) / 150 <= 0.05
        ql = r.query_length
        if ql:
            A.sca_n += 1; A.sca_ok += nm / ql <= 0.10
        q = r.mapping_quality
        for i, c in enumerate(MAPQ_CUTS):
            if q >= c:
                A.mq_n[i] += 1; A.mq_bad_s[i] += not ok_s; A.mq_bad_t[i] += not ok_t
                A.mq_bad_us[i] += not uok_s; A.mq_bad_ut[i] += not uok_t
    if not r.is_unmapped and r.is_proper_pair:
        proper += 1
    o = pair.pop(r.query_name, None)
    if o is None:
        pair[r.query_name] = (m, ok_s, ok_t, uok_s, uok_t)
    else:
        mates = {o[0]: o[1:], m: (ok_s, ok_t, uok_s, uok_t)}
        for k, t in (("strict", 0), ("std", 1)):
            for P, off in ((PC, 0), (PCU, 2)):
                c1, c2 = mates[1][t + off], mates[2][t + off]
                P[k][0 if c1 and c2 else 1 if c1 else 2 if c2 else 3] += 1
        if po:
            po.write(f"{r.query_name}\t{code(mates, 2)}{code(mates, 0)}\n")
if po:
    for name, o in pair.items():
        mates = {1: (False,) * 4, 2: (False,) * 4}; mates[o[0]] = o[1:]
        po.write(f"{name}\t{code(mates, 2)}{code(mates, 0)}\n")
    po.close()

seen_pairs = sum(PC["std"])
half = len(pair)
missing = 0
if a.expected_pairs is not None:
    missing = 2 * a.expected_pairs - ALL.total
    if missing < 0:
        sys.exit(f"{ALL.total} primary records but only {2 * a.expected_pairs} reads expected (duplicates?)")
if M1.total != M2.total:
    print(f"WARNING: {M1.total} R1 vs {M2.total} R2 primary records", file=sys.stderr)

out = []
def emit(metric, value):
    out.append((metric, value))

def block(A, title, extra_missing=0):
    total = A.total + extra_missing
    not_mapped = A.unmapped + extra_missing
    TP, FP, FN, TN = A.ok_s, (A.total - A.unmapped) - A.ok_s, not_mapped, 0
    TP50, FP50, FN50 = A.ok_t, (A.total - A.unmapped) - A.ok_t, not_mapped
    def met(tp, fp, fn, tn):
        p = tp / (tp + fp) if tp + fp else 0; rc = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * p * rc / (p + rc) if p + rc else 0; acc = (tp + tn) / (tp + fp + fn + tn) if tp + fp + fn + tn else 0
        return p, rc, f1, acc
    p5, r5, f5, a5 = met(TP, FP, FN, TN); p50, r50, f50, a50 = met(TP50, FP50, FN50, 0)
    uTP, uFP = A.uok_s, (A.total - A.unmapped) - A.uok_s
    uTP50, uFP50 = A.uok_t, (A.total - A.unmapped) - A.uok_t
    up5, ur5, uf5, ua5 = met(uTP, uFP, FN, 0); up50, ur50, uf50, ua50 = met(uTP50, uFP50, FN50, 0)
    f1all = lambda p, r: 2 * p * r / (p + r) if p + r else 0
    uf5all, uf50all = f1all(up5, ua5), f1all(up50, ua50)
    print(f"\n===== {title} =====")
    print(f"Reads scored: {total:,}" + (f" (including {extra_missing:,} missing from the file)" if extra_missing else ""))
    print("--- Placement by alignment start ---")
    print(f"Correctly mapped (±{a.standard} bp, same strand): {A.ok_t:,}  ({A.ok_t / total:.5f})")
    print(f"Strict accuracy  (±{a.strict} bp, same strand): {A.ok_s:,}  ({A.ok_s / total:.5f})")
    print(f"Not mapped fraction (unmapped OR missing record):   {not_mapped:,}  ({not_mapped / total:.5f})")
    print("--- Placement by unclipped start ---")
    print(f"Correctly mapped, unclipped start (±{a.standard} bp, same strand): {A.uok_t:,}  ({A.uok_t / total:.5f})")
    print(f"Strict accuracy, unclipped start  (±{a.strict} bp, same strand): {A.uok_s:,}  ({A.uok_s / total:.5f})")
    print(f"--- Standard (±{a.standard} bp) ---  TP50 {TP50:,}  FP50 {FP50:,}  FN50 {FN50:,}  TN50 0")
    print(f"Standard Precision {p50:.5f}  Recall {r50:.5f}  F1 {f50:.5f}  Accuracy {a50:.5f}")
    print(f"--- STRICT (±{a.strict} bp) ---  TP {TP:,}  FP {FP:,}  FN {FN:,}  TN 0")
    print(f"Strict Precision {p5:.5f}  Recall {r5:.5f}  F1 {f5:.5f}  Accuracy {a5:.5f}")
    print(f"--- Standard (±{a.standard} bp), unclipped start ---  TP50 {uTP50:,}  FP50 {uFP50:,}  FN50 {FN50:,}  TN50 0")
    print(f"Standard Precision {up50:.5f}  Recall {ur50:.5f}  F1 {uf50:.5f}  Accuracy {ua50:.5f}  (unclipped start)")
    print(f"--- STRICT (±{a.strict} bp), unclipped start ---  TP {uTP:,}  FP {uFP:,}  FN {FN:,}  TN 0")
    print(f"Strict Precision {up5:.5f}  Recall {ur5:.5f}  F1 {uf5:.5f}  Accuracy {ua5:.5f}  (unclipped start)")
    print(f"Recall over all reads, unclipped start: standard {ua50:.5f} (F1 {uf50all:.5f}); strict {ua5:.5f} (F1 {uf5all:.5f})")
    if A.struct_n:
        print(f"Relaxed structural accuracy: {A.struct_ok / A.struct_n:.5f}  ({A.struct_ok:,} of {A.struct_n:,} mapped)")
    if A.sca_n:
        print(f"SCA accuracy:                {A.sca_ok / A.sca_n:.5f}  ({A.sca_ok:,} of {A.sca_n:,} mapped)")
    print(f"Wrong placements: other contig {A.wrong_contig:,}; same contig but wrong strand or > {a.standard} bp {FP50 - A.wrong_contig:,}")
    print(f"--- MAPQ cut-offs (mapped reads at or above; wrong = not correct) ---")
    print(f"{'MAPQ>=':>7} {'reads':>14} {'wrong ±' + str(a.standard):>12} {'rate':>9} {'wrong ±' + str(a.strict):>12} {'rate':>9} {'wrong ±' + str(a.standard) + ' unclip':>18} {'wrong ±' + str(a.strict) + ' unclip':>17}")
    for i, c in enumerate(MAPQ_CUTS):
        n = A.mq_n[i]
        print(f"{c:>7} {n:>14,} {A.mq_bad_t[i]:>12,} {A.mq_bad_t[i] / n if n else 0:>9.6f} {A.mq_bad_s[i]:>12,} {A.mq_bad_s[i] / n if n else 0:>9.6f} {A.mq_bad_ut[i]:>18,} {A.mq_bad_us[i]:>17,}")
    pre = title.split()[0].lower()
    for k, v in (("reads", total), ("correct_std", A.ok_t), ("correct_strict", A.ok_s), ("not_mapped", not_mapped),
                 ("correct_std_unclipped", A.uok_t), ("correct_strict_unclipped", A.uok_s),
                 ("TP50", TP50), ("FP50", FP50), ("FN50", FN50), ("prec50", p50), ("recall50", r50), ("F1_50", f50), ("acc50", a50),
                 ("TP", TP), ("FP", FP), ("FN", FN), ("prec5", p5), ("recall5", r5), ("F1_5", f5), ("acc5", a5),
                 ("struct_ok", A.struct_ok), ("struct_n", A.struct_n), ("sca_ok", A.sca_ok), ("sca_n", A.sca_n),
                 ("wrong_contig", A.wrong_contig),
                 ("TP50_unclipped", uTP50), ("FP50_unclipped", uFP50), ("prec50_unclipped", up50), ("recall50_unclipped", ur50),
                 ("F1_50_unclipped", uf50), ("acc50_unclipped", ua50), ("TP_unclipped", uTP), ("FP_unclipped", uFP),
                 ("prec5_unclipped", up5), ("recall5_unclipped", ur5), ("F1_5_unclipped", uf5), ("acc5_unclipped", ua5),
                 ("recall50_all_unclipped", ua50), ("F1_50_all_unclipped", uf50all),
                 ("recall5_all_unclipped", ua5), ("F1_5_all_unclipped", uf5all)):
        emit(f"{pre}.{k}", v)
    for i, c in enumerate(MAPQ_CUTS):
        emit(f"{pre}.mapq{c}.reads", A.mq_n[i]); emit(f"{pre}.mapq{c}.wrong_std", A.mq_bad_t[i]); emit(f"{pre}.mapq{c}.wrong_strict", A.mq_bad_s[i])
        emit(f"{pre}.mapq{c}.wrong_std_unclipped", A.mq_bad_ut[i]); emit(f"{pre}.mapq{c}.wrong_strict_unclipped", A.mq_bad_us[i])

print(f"=== HG002 ART 2x150 evaluation: {a.label or a.sam} ===")
print(f"Tolerances: strict {a.strict} bp, standard {a.standard} bp; same contig and strand required")
block(ALL, "ALL reads (R1 + R2)", missing)
block(M1, "R1 reads"); block(M2, "R2 reads")
print(f"\n===== Pairs: which mates are correct =====")
print(f"pairs with both mates in the file: {seen_pairs:,}")
for P, what in ((PCU, "unclipped start"), (PC, "alignment start")):
    print(f"{what:>26} {'both':>14} {'only R1':>12} {'only R2':>12} {'neither':>12}")
    for k, tol in (("std", a.standard), ("strict", a.strict)):
        c = P[k]
        print(f"{'±' + str(tol) + ' bp':>26} " + " ".join(f"{x:>{w},}" for x, w in zip(c, (14, 12, 12, 12))))
        if seen_pairs:
            print(f"{'':>26} " + " ".join(f"{x / seen_pairs:>{w}.5f}" for x, w in zip(c, (14, 12, 12, 12))))
print(f"mapped reads flagged proper pair (0x2): {proper:,}; mates without their partner in the file: {half:,}")
for P, pre in ((PC, "pairs"), (PCU, "pairs_unclipped")):
    for k in ("std", "strict"):
        for name, x in zip(("both", "only_r1", "only_r2", "neither"), P[k]):
            emit(f"{pre}.{k}.{name}", x)
emit("pairs.seen", seen_pairs); emit("reads.proper_pair", proper); emit("reads.missing", missing)
if a.tsv:
    with open(a.tsv, "w") as fh:
        for k, v in out:
            fh.write(f"{a.label or a.sam}\t{k}\t{v}\n")
