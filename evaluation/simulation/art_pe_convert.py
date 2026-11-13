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
# usage: art_pe_convert.py ART_PREFIX CHAIN CHM13_CONTIG_FA HAP CONTIG OUTDIR
import bisect, gzip, re, sys

if len(sys.argv) != 7:
    sys.exit("usage: art_pe_convert.py ART_PREFIX CHAIN CHM13_CONTIG_FA HAP CONTIG OUTDIR")
prefix, chain_path, ref_fa, hap, chrom, outdir = sys.argv[1:7]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
SEP = "\x1f"
REF = "".join(l.strip() for l in open(ref_fa) if l[0] != ">").upper()

def load_chain(path, contig):
    blocks, cur, t, q = [], False, 0, 0
    for ln in open(path):
        f = ln.split()
        if not f:
            continue
        if f[0] == "chain":
            cur = f[7] == contig
            if cur:
                assert f[2] == f[7] and f[4] == f[9] == "+", ln
                assert int(f[3]) == len(REF), f"chain t size {f[3]} != CHM13 contig length {len(REF)}"
                t, q = int(f[5]), int(f[10])
            continue
        if not cur:
            continue
        size = int(f[0])
        blocks.append((q, t, size))
        q += size; t += size
        if len(f) == 3:
            t += int(f[1]); q += int(f[2])
    assert blocks, f"no chain for {contig} in {path}"
    return blocks

B = load_chain(chain_path, chrom)
QS = [b[0] for b in B]

def segments(p, n):
    end = p + n
    b = bisect.bisect_right(QS, p) - 1
    while p < end:
        if b >= 0 and p < B[b][0] + B[b][2]:
            q, t, sz = B[b]
            k = min(end, q + sz) - p
            yield k, t + (p - q)
            p += k
        else:
            nq = B[b + 1][0] if b + 1 < len(B) else end
            if p >= nq:
                b += 1
                continue
            k = min(end, nq) - p
            yield k, None
            p += k

def compose(hpos, hcig, seq):
    ops = []

    def emit(op, n):
        if n > 0:
            if ops and ops[-1][0] == op:
                ops[-1][1] += n
            else:
                ops.append([op, n])

    p, i = hpos - 1, 0
    first = last = None
    for n, op in CIG.findall(hcig):
        n = int(n)
        if op in "=XM":
            for k, t in segments(p, n):
                if t is None:
                    emit("I", k)
                else:
                    if last is not None and t > last + 1:
                        emit("D", t - last - 1)
                    if first is None:
                        first = t
                    rs, fs = seq[i:i + k], REF[t:t + k]
                    if rs == fs:
                        emit("=", k)
                    else:
                        for a, c in zip(rs, fs):
                            emit("=" if a == c else "X", 1)
                    last = t + k - 1
                i += k
            p += n
        elif op == "I":
            emit("I", n); i += n
        elif op == "D":
            for k, t in segments(p, n):
                if t is not None and first is not None:
                    if t > last + 1:
                        emit("D", t - last - 1)
                    emit("D", k); last = t + k - 1
            p += n
        else:
            sys.exit(f"unexpected ART CIGAR op {op} in {hcig}")
    if first is None:
        return None
    while ops and ops[-1][0] == "D":
        last -= ops.pop()[1]
    if ops[0][0] == "I":
        ops[0][0] = "S"
    if ops[-1][0] == "I":
        ops[-1][0] = "S"
    qlen = sum(n for op, n in ops if op in "=XIS")
    if qlen != len(seq):
        sys.exit(f"composed CIGAR consumes {qlen} bases, read has {len(seq)}: {hcig}")
    nm = sum(n for op, n in ops if op in "XID")
    return first + 1, last + 1, "".join(f"{n}{op}" for op, n in ops), nm, ops[0][1] if ops[0][0] == "S" else 0

def fq(fh):
    while True:
        h = fh.readline()
        if not h:
            return
        s = fh.readline().rstrip("\n"); fh.readline(); q = fh.readline().rstrip("\n")
        yield h[1:].rstrip("\n"), s, q

sam = open(prefix + ".sam")

def rec():
    while True:
        ln = sam.readline()
        if not ln:
            return None
        if ln[0] != "@":
            return ln.rstrip("\n").split("\t")

f1, f2 = fq(open(prefix + "1.fq")), fq(open(prefix + "2.fq"))
po = gzip.open(f"{outdir}/pairs.tsv.gz", "wt", compresslevel=3)
hp_tag = hap[1:]
n_pairs = n_bases = n_soft = n_nm = 0
for (n1, s1, q1), (n2, s2, q2) in zip(f1, f2):
    a, b = rec(), rec()
    if a is None or b is None:
        sys.exit(f"SAM shorter than FASTQ at {n1}")
    base = n1[:-2]
    if not (n1.endswith("/1") and n2 == base + "/2" and a[0] == base and b[0] == base):
        sys.exit(f"name/order mismatch: {n1} {n2} {a[0]} {b[0]}")
    fa, fb = int(a[1]), int(b[1])
    if not (fa & 0x40 and fb & 0x80):
        sys.exit(f"mate order: {base} flags {fa} {fb}")
    al = []
    for r, fl, s in ((a, fa, s1), (b, fb, s2)):
        if (r[9][::-1].translate(COMP) if fl & 0x10 else r[9]) != s:
            sys.exit(f"FASTQ/SAM sequence mismatch: {base} flag {fl}")
        c = compose(int(r[3]), r[5], r[9])
        if c is None:
            sys.exit(f"read entirely inside a haplotype insertion: {base}")
        al.append(c)
        n_soft += "S" in c[2]; n_nm += c[3]
    (p1, e1, c1, nm1, lc1), (p2, e2, c2, nm2, lc2) = al
    o1 = "-" if fa & 0x10 else "+"; o2 = "-" if fb & 0x10 else "+"
    name = f"{hap}-{base.rsplit('-', 1)[1]}:{chrom}:{p1}-{e1}{o1}:{p2}-{e2}{o2}:{nm1},{nm2}:{lc1},{lc2}"
    span = max(e1, e2) - min(p1, p2) + 1
    t1 = span if (p1, 0) <= (p2, 1) else -span
    recs = []
    for r, fl, (p, e, c, nm, _), pn, tl in ((a, fa, al[0], p2, t1), (b, fb, al[1], p1, -t1)):
        recs.append(SEP.join((name, str(fl), chrom, str(p), "255", c, "=", str(pn), str(tl), r[9], r[10],
                              f"NM:i:{nm}", f"HP:i:{hp_tag}", f"XP:i:{r[3]}", f"XC:Z:{r[5]}")))
    po.write(f"{name}\t{s1}\t{q1}\t{s2}\t{q2}\t{recs[0]}\t{recs[1]}\n")
    n_pairs += 1; n_bases += len(s1) + len(s2)
if rec() is not None:
    sys.exit("SAM longer than FASTQ")
po.close()
print(f"{hap}\t{chrom}\t{n_pairs}\t{n_bases}\t{n_soft}\t{n_nm}")
