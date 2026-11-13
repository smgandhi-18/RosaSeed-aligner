# Example: check an installation

A small end-to-end run on human chromosome 21 (T2T-CHM13v2.0, NC_060945.1, 45 Mbp) that checks the
aligner, the index builder and the whole pipeline in about two minutes, before you build a
full-size index.

`reads_R1.fq.gz` and `reads_R2.fq.gz` hold 10,000 read pairs (2x150 bp) taken from the paper's
simulated HG002 reads on chromosome 21. Each read name carries its true position on CHM13 (format
in [evaluation/README.md](../evaluation/README.md#simulated-reads)), so the script can check where
each read was placed.

## Run

With `RS` and `W` as in the main [README](../README.md#two-directories), and the aligner built as
in its step 2:

```bash
cd "$W"
"$RS/example/run_example.sh" "$RS/rosaseed-bwa-mem3/bwa-mem3"     # or bin/bwa-mem3-rosaseed
```

The script downloads chromosome 21 from NCBI and checks its sequence, builds the BWA-MEM3 index and
the RosaSeed 2-step index (`-j 14`), aligns the reads with 4 threads and counts how many were placed
within 50 bp of their true position. It writes about 3.7 GB to `$W/rosaseed_example/` (a second
argument chooses another directory) and needs about 3 GB of RAM.

## Expected output

```
== 1/4 chromosome 21
== 2/4 BWA-MEM3 index
== 3/4 RosaSeed index (2-step, 14 nt jump table)
== 4/4 alignment
reads 20000, mapped 20000, placed within 50 bp of the true position 18320 (91.60%)
reads with MAPQ >= 1: 18240, placed within 50 bp 18148 (99.50%)
output: rosaseed_example/example.sam
```

The reads not placed at their true position come almost all from the first 12 Mbp of chromosome
21, the short arm and centromere, which consist of ribosomal DNA arrays and satellite repeats with
many identical copies. There a read has no unique position; the aligner places it on one of the
copies and gives it mapping quality 0. On the long arm 99.9% of the reads are placed correctly.

If a step fails, the script names the log file to look at: `bm3/index.log`, `rs2step.log` or
`align.log` in the output directory. If the alignment step reports that RosaSeed was not active,
the binary was built without `PRESET=rosaseed`.
