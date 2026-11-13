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
# usage: art_pe_validate.py CHM13_CONTIG_FA JOBDIR:HAP_CONTIG_FA [JOBDIR:HAP_CONTIG_FA ...]
import gzip, re, sys

CIG = re.compile(r"(\d+)([MIDNSHP=X])")

def fasta(path):
    return "".join(l.strip() for l in open(path) if l[0] != ">").upper()

def walk(seq, ref, pos, cig):
    p, i, bad, nm = pos - 1, 0, 0, 0
    for k, op in CIG.findall(cig):
        k = int(k)
        if op == "=":
            bad += seq[i:i + k] != ref[p:p + k]; i += k; p += k
        elif op == "X":
            bad += any(seq[i + j] == ref[p + j] for j in range(k)); i += k; p += k; nm += k
        elif op == "I":
            i += k; nm += k
        elif op == "S":
            i += k
        elif op == "D":
            p += k; nm += k
    return bad + (i != len(seq)), p, nm

if len(sys.argv) < 3:
    sys.exit("usage: art_pe_validate.py CHM13_CONTIG_FA JOBDIR:HAP_CONTIG_FA [JOBDIR:HAP_CONTIG_FA ...]")
ref = fasta(sys.argv[1])
ok = True
for spec in sys.argv[2:]:
    jobdir, hap_fa = spec.split(":")
    hs = fasta(hap_fa)
    n = hbad = rbad = fbad = with_var = 0
    nm_h = nm_r = 0
    for ln in gzip.open(f"{jobdir}/pairs.tsv.gz", "rt"):
        f = ln.rstrip("\n").split("\t")
        name = f[0]
        r1, r2 = f[5].split("\x1f"), f[6].split("\x1f")
        p = name.split(":")
        spans = []; nms = []; clips = []
        for m, r in enumerate((r1, r2)):
            seq, pos, cig = r[9], int(r[3]), r[5]
            tags = dict((t[:2], t[5:]) for t in r[11:])
            b, hend, nh = walk(seq, hs, int(tags["XP"]), tags["XC"]); hbad += b
            b, end, nr = walk(seq, ref, pos, cig); rbad += b
            nm_h += nh; nm_r += nr; with_var += nr != nh
            fbad += int(tags["NM"]) != nr or r[0] != name
            spans.append((pos, end)); nms.append(tags["NM"])
            clips.append(int(cig.split("S")[0]) if re.match(r"^\d+S", cig) else 0)
            n += 1
        (a1, b1), (a2, b2) = spans
        fbad += p[2] != f"{a1}-{b1}{'-' if int(r1[1]) & 16 else '+'}" or p[3] != f"{a2}-{b2}{'-' if int(r2[1]) & 16 else '+'}"
        fbad += p[4] != f"{nms[0]},{nms[1]}" or p[5] != f"{clips[0]},{clips[1]}"
        span = max(b1, b2) - min(a1, a2) + 1
        fbad += int(r1[7]) != a2 or int(r2[7]) != a1 or abs(int(r1[8])) != span or int(r1[8]) != -int(r2[8])
    depth = n * 150 / len(hs)
    print(f"{jobdir.rsplit('/', 1)[-1]}: {n // 2:,} pairs, depth {depth:.3f}x")
    print(f"  violations: haplotype walk {hbad}, CHM13 walk {rbad}, name/mate fields {fbad}")
    print(f"  mean edit distance per read: to haplotype {nm_h / n:.3f} (ART errors), to CHM13 {nm_r / n:.3f} "
          f"(errors + HG002 variants); reads differing from CHM13 beyond ART errors {100 * with_var / n:.2f}%")
    good = hbad == 0 and rbad == 0 and fbad == 0 and abs(depth - 2.5) < 0.1
    print(f"  -> {'PASS' if good else 'FAIL'}")
    ok &= good
sys.exit(0 if ok else 1)
