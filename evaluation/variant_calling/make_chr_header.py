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
# usage: make_chr_header.py <accession_to_chr.tsv> <in.bam> <out_header.sam>
import subprocess, sys

if len(sys.argv) != 4:
    sys.exit(f"usage: {sys.argv[0]} <map.tsv> <in.bam> <out.sam>")
mapfile, bam, out = sys.argv[1], sys.argv[2], sys.argv[3]

m = {}
for line in open(mapfile):
    f = line.split()
    if len(f) >= 2:
        m[f[0]] = f[1]
if not m:
    sys.exit(f"no mappings read from {mapfile}")

hdr = subprocess.run(["samtools", "view", "-H", bam],
                     capture_output=True, text=True, check=True).stdout

lines, renamed, already, unknown = [], 0, 0, []
for line in hdr.splitlines():
    if line.startswith("@SQ"):
        parts = line.split("\t")
        for i, p in enumerate(parts):
            if p.startswith("SN:"):
                name = p[3:]
                if name in m:
                    parts[i] = "SN:" + m[name]; renamed += 1
                elif name.startswith("chr"):
                    already += 1
                else:
                    unknown.append(name)
        lines.append("\t".join(parts))
    else:
        lines.append(line)

with open(out, "w") as fh:
    fh.write("\n".join(lines) + "\n")

print(f"[hdr] {renamed} renamed, {already} already chr-named, "
      f"{len(unknown)} unmapped{': ' + ', '.join(unknown[:3]) if unknown else ''}")
if renamed == 0 and already == 0:
    sys.exit("no @SQ line could be named: refusing to produce a useless header")
