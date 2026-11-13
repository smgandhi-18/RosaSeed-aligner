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
# usage: bootstrap_f1.py --region wg=GLOB [--region genes=GLOB ...] [--ref NAME] [--reps 1000] [--block 1000000]
#                        [--seed 20261017] [--only A,B] [--margin PP] OUTDIR
import argparse, csv, glob, gzip, os, sys
import numpy as np

TYPES = ("SNP", "INDEL")
TTP, TFN, QTP, QFP = range(4)

def count_vcf(path, block, cache):
    if os.path.exists(cache):
        z = np.load(cache, allow_pickle=True)
        return z["keys"].tolist(), z["counts"]
    idx, rows = {}, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            key = (p[0], int(p[1]) // block)
            k = idx.get(key)
            if k is None:
                k = idx[key] = len(rows)
                rows.append([[0, 0, 0, 0], [0, 0, 0, 0]])
            fmt = p[8].split(":")
            ibd, ibvt = fmt.index("BD"), fmt.index("BVT")
            t = p[9].split(":")
            q = p[10].split(":")
            tbd = t[ibd] if ibd < len(t) else "."
            tbvt = t[ibvt] if ibvt < len(t) else "."
            qbd = q[ibd] if ibd < len(q) else "."
            qbvt = q[ibvt] if ibvt < len(q) else "."
            if tbd in ("TP", "FN") and tbvt in TYPES:
                rows[k][TYPES.index(tbvt)][TTP if tbd == "TP" else TFN] += 1
            if qbd in ("TP", "FP") and qbvt in TYPES:
                rows[k][TYPES.index(qbvt)][QTP if qbd == "TP" else QFP] += 1
    keys = list(idx.keys())
    counts = np.array(rows, dtype=np.int64).reshape(len(rows), 2, 4)
    np.savez(cache, keys=np.array(keys, dtype=object), counts=counts)
    return keys, counts

def f1(c):
    rec = c[..., TTP] / np.maximum(c[..., TTP] + c[..., TFN], 1)
    pre = c[..., QTP] / np.maximum(c[..., QTP] + c[..., QFP], 1)
    return np.where(rec + pre > 0, 2 * rec * pre / np.maximum(rec + pre, 1e-300), 0.0)

def check_summary(vcf, tot):
    summ = vcf[:-len(".vcf.gz")] + ".summary.csv"
    if not os.path.exists(summ):
        return [f"no summary.csv next to {vcf}"]
    bad = []
    with open(summ) as f:
        for r in csv.DictReader(f):
            if r["Filter"] != "PASS" or r["Type"] not in TYPES:
                continue
            c = tot[TYPES.index(r["Type"])]
            want = (int(r["TRUTH.TP"]), int(r["TRUTH.FN"]), int(r["QUERY.FP"]))
            got = (int(c[TTP]), int(c[TFN]), int(c[QFP]))
            if want != got:
                bad.append(f"{r['Type']}: hap.py TP/FN/FP {want} vs counted {got}")
            if abs(float(f1(c.astype(float))) - float(r["METRIC.F1_Score"])) > 1e-5:
                bad.append(f"{r['Type']}: hap.py F1 {r['METRIC.F1_Score']} vs counted {float(f1(c.astype(float))):.6f}")
    return bad

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument("--block", type=int, default=1_000_000)
    ap.add_argument("--ref", default="bwa-mem2")
    ap.add_argument("--seed", type=int, default=20261017)
    ap.add_argument("--only", default="", help="comma-separated aligner names (default: all found)")
    ap.add_argument("--margin", type=float, default=None,
                    help="equivalence margin in pp; adds a TOST verdict (90%% CI inside +-margin)")
    ap.add_argument("--region", action="append", required=True, metavar="NAME=GLOB",
                    help="hap.py per-variant VCFs of one region, e.g. wg='happy/wg/*/*.vcf.gz'; repeat per region")
    a = ap.parse_args()
    REGIONS = dict(r.split("=", 1) for r in a.region)
    os.makedirs(os.path.join(a.outdir, "cache"), exist_ok=True)
    only = set(x for x in a.only.split(",") if x)
    rng = np.random.default_rng(a.seed)
    out_rows, problems = [], []

    for region, pattern in REGIONS.items():
        vcfs = {}
        for v in sorted(glob.glob(pattern)):
            name = os.path.basename(v)[:-len(".vcf.gz")]
            if only and name not in only and name != a.ref:
                continue
            vcfs[name] = v
        if a.ref not in vcfs:
            problems.append(f"{region}: reference {a.ref} missing, region skipped")
            continue
        names = [a.ref] + sorted(n for n in vcfs if n != a.ref)

        per = {}
        for n in names:
            cache = os.path.join(a.outdir, "cache", f"{region}__{n}__b{a.block}.npz")
            keys, counts = count_vcf(vcfs[n], a.block, cache)
            per[n] = dict(zip(map(tuple, keys), counts))
            bad = check_summary(vcfs[n], counts.sum(axis=0))
            problems += [f"{region}/{n}: {b}" for b in bad]
            print(f"[{region}] {n}: {len(keys)} blocks, {'OK' if not bad else 'MISMATCH'}", file=sys.stderr)

        blocks = sorted(set().union(*(per[n].keys() for n in names)))
        B = len(blocks)
        arr = np.zeros((len(names), B, 2, 4), dtype=np.float64)
        for i, n in enumerate(names):
            for j, b in enumerate(blocks):
                c = per[n].get(b)
                if c is not None:
                    arr[i, j] = c

        obs = f1(arr.sum(axis=1))
        diffs = np.empty((a.reps, len(names), 2))
        for r in range(a.reps):
            w = np.bincount(rng.integers(0, B, B), minlength=B).astype(np.float64)
            s = np.einsum("j,ijtk->itk", w, arr)
            fr = f1(s)
            diffs[r] = fr - fr[0]
        for i, n in enumerate(names[1:], start=1):
            for t, ty in enumerate(TYPES):
                d = diffs[:, i, t] * 100
                lo, hi = np.percentile(d, [2.5, 97.5])
                lo90, hi90 = np.percentile(d, [5, 95])
                dobs = (obs[i, t] - obs[0, t]) * 100
                verdict = "higher" if lo > 0 else "lower" if hi < 0 else "no detectable difference"
                tost = ("" if a.margin is None else
                        "equivalent" if (-a.margin < lo90 and hi90 < a.margin) else "not shown equivalent")
                out_rows.append(dict(region=region, type=ty, aligner=n, f1=f"{obs[i, t]:.6f}",
                                     ref_f1=f"{obs[0, t]:.6f}", dF1_pp=f"{dobs:+.4f}",
                                     ci95_lo_pp=f"{lo:+.4f}", ci95_hi_pp=f"{hi:+.4f}",
                                     ci90_lo_pp=f"{lo90:+.4f}", ci90_hi_pp=f"{hi90:+.4f}",
                                     frac_reps_positive=f"{(d > 0).mean():.3f}", verdict=verdict,
                                     tost=tost, margin_pp="" if a.margin is None else f"{a.margin:g}",
                                     blocks=B))

    if out_rows:
        with open(os.path.join(a.outdir, "bootstrap_f1.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
            w.writeheader(); w.writerows(out_rows)
        with open(os.path.join(a.outdir, "bootstrap_f1.md"), "w") as f:
            f.write(f"# F1 difference vs {a.ref}: {a.block // 1000} kb block bootstrap, {a.reps} reps, seed {a.seed}"
                    + ("" if a.margin is None else f", equivalence margin +-{a.margin:g} pp (TOST, 90% CI)") + "\n\n")
            f.write("| Region | Type | Aligner | F1 | dF1 (pp) | 95% CI (pp) | 90% CI (pp) | difference | equivalence |\n"
                    "|---|---|---|---|---|---|---|---|---|\n")
            for r in out_rows:
                f.write(f"| {r['region']} | {r['type']} | {r['aligner']} | {r['f1']} | {r['dF1_pp']} | "
                        f"{r['ci95_lo_pp']} to {r['ci95_hi_pp']} | {r['ci90_lo_pp']} to {r['ci90_hi_pp']} | "
                        f"{r['verdict']} | {r['tost'] or '(no margin set)'} |\n")
    with open(os.path.join(a.outdir, "checks.txt"), "w") as f:
        f.write("\n".join(problems) + ("\n" if problems else "all totals match hap.py summary.csv\n"))
    print(f"done: {len(out_rows)} rows; {len(problems)} problem(s); see {a.outdir}", file=sys.stderr)
    return 1 if problems else 0

if __name__ == "__main__":
    sys.exit(main())
