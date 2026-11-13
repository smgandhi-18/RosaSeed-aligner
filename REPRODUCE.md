# Reproducing the experiments

This file is only for repeating the experiments of the paper. To install RosaSeed and use it on
your own data, follow the [README](README.md) instead.

Here the steps are given in the order to run them, with the exact commands and settings of the
paper. The tools themselves are explained in the other documents, which this file links to:
[README.md](README.md) (building and running RosaSeed),
[index-builder/README.md](index-builder/README.md) (index builder options and output files) and
[evaluation/README.md](evaluation/README.md) (the accuracy scripts).

All runs used one machine: AMD Ryzen Threadripper PRO 5965WX (24 cores, 48 threads, Zen 3), about
310 GiB of RAM, Ubuntu 26.04 LTS, GCC 15.2.

## Overview

| Step | What it does | Time (human genome) |
|---|---|---|
| 1. [Setup](#1-setup) | sets the repository and work directories | |
| 2. [Data](#2-data) | downloads the reference, the HG002 reads, the truth set and the annotation (about 95 GB) | depends on the network |
| 3. [Build RosaSeed](#3-build-rosaseed) | compiles the nine RosaSeed binaries of the paper | minutes each |
| 4. [Baselines and other aligners](#4-baselines-and-other-aligners) | builds BWA-MEM3, BWA-MEM2 and the other aligners, and their indexes | minutes to an hour per index |
| 5. [RosaSeed indexes](#5-rosaseed-indexes) | builds the 2-step, 1-step and 3-step indexes | about 45 minutes for the 2-step index |
| 6. [Speed and memory](#6-speed-and-memory-one-thread) | times each configuration on all HG002 reads with one thread | about 5 hours (RosaSeed) to 2 days (bowtie2) per run |
| 7. [Thread scaling](#7-thread-scaling) | draws three read samples and times each configuration at 1 to 48 threads | |
| 8. [Variant calling accuracy](#8-variant-calling-accuracy) | aligns all reads, calls variants with DeepVariant, scores them with hap.py | several hours per configuration |
| 9. [Read placement accuracy](#9-read-placement-accuracy) | simulates reads with known positions and scores each aligner on them | |

Steps 6 to 9 need steps 1 to 5 and are independent of each other.

---

## 1. Setup

The two directories of the [README](README.md#two-directories): `RS`, where the repository is, and
`W`, the work directory for all data and results. Every command below is run from `$W`.

```bash
RS=$HOME/RosaSeed-aligner
W=/data/rosaseed_work
mkdir -p "$W" && cd "$W"
```

Software: the requirements of the [README](README.md#software), plus `wget`, `md5sum`,
`samtools`, GNU `time` (`/usr/bin/time`, package `time`) and bash. Steps 8 and 9 need the tools
listed in [evaluation/README.md](evaluation/README.md#tools).

Disk space in `$W`: the three RosaSeed indexes take about 385 GiB, the BWA-MEM3 and BWA-MEM2 indexes about 37 GiB,
the reads 93 GB, and the sorted BAM of each configuration in step 8 about 62 GB.

---

## 2. Data

Downloads the input files into `$W`. The checksums confirm that each file is exactly the one the
paper used.

**Reference.** T2T-CHM13v2.0 (RefSeq GCF_009914755.1) without the mitochondrial genome: the 24
contigs NC_060925.1 to NC_060948.1, 3,117,275,501 bp.

```bash
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz
zcat GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz | awk '/^>/ { keep = ($1 != ">NC_012920.1") } keep' > genome.fna
md5sum genome.fna     # 9621f8e9e8cbf0d2c020677714195ac3
samtools faidx genome.fna
```

**Reads.** GIAB HG002 NIST Illumina 2x250 bp, lane 1: 17 chunk pairs, 437,925,588 reads, 93 GB.
`evaluation/hg002_reads.md5` holds the checksums of the files as GIAB serves them, which are the files
the paper used (checked 2026-11-15). The lists in GIAB's folder (`md5_orig`, `004to016corrected.md5sum`)
do not match the served files.

```bash
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/HG002_NA24385_son/NIST_Illumina_2x250bps/reads
mkdir -p reads && cd reads
for i in $(seq -w 1 17); do
  wget "$G/D1_S1_L001_R1_0$i.fastq.gz" "$G/D1_S1_L001_R2_0$i.fastq.gz"
done
md5sum -c "$RS/evaluation/hg002_reads.md5"     # 34 files, all OK
cd ..
```

**Truth set.** GIAB HG002-T2T-Q100 v1.1 small-variant benchmark on CHM13v2.0, draft release
defrabb V0.019 (2024-11-13). Later drafts reuse the same file names with different contents.

```bash
G=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/NIST_HG002_DraftBenchmark_defrabbV0.019-20241113
for f in CHM13v2.0_HG2-T2TQ100-V1.1_smvar.vcf.gz CHM13v2.0_HG2-T2TQ100-V1.1_smvar.vcf.gz.tbi \
         CHM13v2.0_HG2-T2TQ100-V1.1_smvar.benchmark.bed; do wget "$G/$f"; done
md5sum CHM13v2.0_HG2-T2TQ100-V1.1_smvar.vcf.gz         # fdc6d410b904779e8f116b60e54f8e27
md5sum CHM13v2.0_HG2-T2TQ100-V1.1_smvar.benchmark.bed  # 6cfff916d4652a9c630700ea4424b965
```

**Annotation** (protein-coding genes and CDS):

```bash
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz
```

---

## 3. Build RosaSeed

Compiles the RosaSeed binaries of the paper into `$W/bin`, one per preset for BWA-MEM3 and for BWA-MEM2. The presets
are explained in the [README](README.md#presets).

```bash
mkdir -p bin
for p in rosaseed rapid fixedpivots compact 3step; do
  make -C "$RS/rosaseed-bwa-mem3" -j 8 arch=avx2 CXX=g++ PRESET=$p && cp "$RS/rosaseed-bwa-mem3/bwa-mem3" bin/bwa-mem3-$p
done
for p in rosaseed fixedpivots compact 3step; do
  make -C "$RS/rosaseed-bwa-mem2" clean
  make -C "$RS/rosaseed-bwa-mem2" -j 8 arch=native CXX=g++ PRESET=$p && cp "$RS/rosaseed-bwa-mem2/bwa-mem2" bin/bwa-mem2-$p
done
```

---

## 4. Baselines and other aligners

Builds the aligners RosaSeed is compared with, and their indexes. Each was built from the source named here with its own build instructions, using GCC 15.2 unless
noted, and copied to `bin/`. The BWA-MEM3 and BWA-MEM2 indexes built here are also the
BWA-MEMx indexes of the RosaSeed builds.

| Aligner | Source and build | Index | Run (after `-t N`) |
|---|---|---|---|
| BWA-MEM3 v0.15.1 | https://github.com/fg-labs/bwa-mem3, tag v0.15.1 (clone with `--recursive`); `make -j 8 arch=avx2 CXX=g++` | `mkdir -p idx/bm3 && bin/bwa-mem3 index -p idx/bm3/genome -t 24 genome.fna && bin/bwa-mem3 re-sa -u 1 -t 24 idx/bm3/genome` | `bin/bwa-mem3 mem -R RG idx/bm3/genome R1 R2` (fast mode: add `--fast`) |
| BWA-MEM2 | https://github.com/bwa-mem2/bwa-mem2, commit cf4306a (release 2.2.1 plus nine later commits; reports version 2.2.1). The same code as `rosaseed-bwa-mem2` built without a preset: `make -C "$RS/rosaseed-bwa-mem2" clean` and `make -C "$RS/rosaseed-bwa-mem2" -j 8 arch=native CXX=g++` | `mkdir -p idx/bm2 && bin/bwa-mem2 index -p idx/bm2/genome genome.fna` | `bin/bwa-mem2 mem -R RG idx/bm2/genome R1 R2` |
| ERT | https://github.com/arun-sub/bwa-mem2, branch master, commit 48cad43; its binary is also called `bwa-mem2`, copy it to `bin/bwa-mem2-ert` | `bin/bwa-mem2-ert index -a ert genome.fna` | `bin/bwa-mem2-ert mem -k 19 -Z -R RG genome.fna R1 R2` |
| ERT2 | ERT with its seeding phase 2 disabled and phase 3 using `last_pivot(..., 3)` instead of `last()` (not included here) | the ERT index | as ERT |
| minimap2 2.31 | https://github.com/lh3/minimap2, tag v2.31 | `minimap2 -x sr -t 24 -d t2t.sr.mmi genome.fna` | `minimap2 -ax sr -R RG t2t.sr.mmi R1 R2` |
| strobealign 0.19.0 | https://github.com/ksahlin/strobealign, tag v0.19.0; `RUSTFLAGS='-C target-cpu=native' cargo build --release --locked` (rustc 1.97.0) | `strobealign -t 24 -r 250 --create-index genome.fna` | `strobealign --use-index --rg-id=HG002 --rg=SM:HG002 --rg=PL:ILLUMINA --rg=LB:HG002_L001 --rg=PU:L001 genome.fna R1 R2` |
| minibwa 0.7 | https://github.com/lh3/minibwa, tag v0.7 | `minibwa index genome.fna` | `minibwa map -R RG genome.fna R1 R2` |
| bowtie2 2.5.1 | source release 2.5.1, built with its Makefile (GCC 9.4) | `mkdir -p bt2 && bowtie2-build --large-index --threads 24 genome.fna bt2/genome` | `bowtie2 -X 1000 --reorder -x bt2/genome --rg-id HG002 --rg SM:HG002 --rg PL:ILLUMINA --rg LB:HG002_L001 --rg PU:L001 -1 R1 -2 R2` |
| BWA-MEM2 FastAlign | https://github.com/zzhofict/BWA-FastAlign, release v1.0.0, built with **GCC 12** (GCC 15 builds crash in paired-end mode) | `mkdir -p fa && bwa-fastalign index -p fa/genome genome.fna` | `bwa-fastalign mem -R RG fa/genome R1 R2` |

`RG` is `'@RG\tID:HG002\tSM:HG002\tPL:ILLUMINA\tLB:HG002_L001\tPU:L001'`; `R1` and `R2` are the
read files (see below).

- `re-sa -u 1` resamples BWA-MEM3's suffix array from every 8th to every 2nd row, the
  configuration of BWA-MEM3's own published benchmarks. It changes the speed of the BWA-MEM3
  baseline only: in RosaSeed mode BWA-MEM3 does not load its FM-index. The BWA-MEM2
  index keeps its default (every 8th row).
- strobealign's `-r 250` builds the index for 250 bp reads, which `--use-index` then selects.
- The ERT, minibwa, bowtie2 and BWA-MEM2 indexes were built with each tool's index command before
  the other measurements; options beyond those shown were not recorded.
- Some builds had stage timers added for the seeding-time measurements (not included here).
  minimap2, minibwa and FastAlign: the single-thread timings used the timer builds, whose
  alignments were checked to be identical to the plain builds; the accuracy runs used the plain
  builds. ERT, ERT2 and bowtie2: only timer builds were made, and both timings and accuracy come
  from them; the ERT build gave the same alignments as BWA-MEM2 on a 50,000-pair check.

---

## 5. RosaSeed indexes

Builds the three RosaSeed indexes into `$W/idx/` (about 385 GiB in total). Each builder prints its
stages as it runs; options, output files and memory needs are in
[index-builder/README.md](index-builder/README.md).

```bash
"$RS/index-builder/2step/build_2step_pipeline.sh" -j 14,15 -o idx/2step genome.fna   # RosaSeed, Rapid, FixedPivots
"$RS/index-builder/1step/build_compact_pipeline.sh" -j 14,15 -o idx/1step genome.fna  # Compact
"$RS/index-builder/3step/build_3step_pipeline.sh" -o idx/3step genome.fna             # 3Base
```

---

## 6. Speed and memory (one thread)

The single-thread speed and peak memory of each configuration. Each aligner reads all 17 chunk pairs through `zcat` in separate processes, writes its output to
`/dev/null`, and is timed with GNU time (`/usr/bin/time`, package `time`):

```bash
R1=( reads/D1_S1_L001_R1_0{01..17}.fastq.gz ); R2=( reads/D1_S1_L001_R2_0{01..17}.fastq.gz )
RG='@RG\tID:HG002\tSM:HG002\tPL:ILLUMINA\tLB:HG002_L001\tPU:L001'
/usr/bin/time -v bin/bwa-mem3-rosaseed mem -t 1 -k 19 --rs-index idx/2step/ --rs-cap 2000 -R "$RG" \
    idx/bm3/genome <(zcat "${R1[@]}") <(zcat "${R2[@]}") > /dev/null
```

The wall time includes loading the indexes. A single-thread run over all reads takes from about
5 hours (RosaSeed) to more than a day, so the load time is a small part of it.

The other configurations replace the binary and the arguments between `-t 1` and `-R`:

| Configuration | Binary | Arguments | BWA-MEMx index |
|---|---|---|---|
| RosaSeed | `bin/bwa-mem3-rosaseed` | `-k 19 --rs-index idx/2step/ --rs-cap 2000` | `idx/bm3/genome` |
| RosaSeed-Rapid | `bin/bwa-mem3-rapid` | `-k 19 --rs-index idx/2step/ --rs-cap 200` | `idx/bm3/genome` |
| RosaSeed-FixedPivots | `bin/bwa-mem3-fixedpivots` | `-k 19 --rs-index idx/2step/ --rs-cap 2000 --rs-pivots-b 3` | `idx/bm3/genome` |
| RosaSeed-Compact | `bin/bwa-mem3-compact` | `-k 19 --rs-index idx/1step/ --rs-cap 5000` | `idx/bm3/genome` |
| RosaSeed-3Base | `bin/bwa-mem3-3step` | `-k 19 --rs-index idx/3step/ --rs-cap 2000 --rs-pivots-b 3` | `idx/bm3/genome` |
| fast mode of the above | same | the same, with `--fast -y 20` | `idx/bm3/genome` |
| RosaSeed variants with BWA-MEM2 | `bin/bwa-mem2-<preset>` | the same RosaSeed arguments | `idx/bm2/genome` |
| BWA-MEM3 v0.15.1 | `bin/bwa-mem3` | none (fast mode: `--fast`) | `idx/bm3/genome` |
| BWA-MEM2 | `bin/bwa-mem2` | none | `idx/bm2/genome` |

The other aligners use the run commands of the table in [Baselines and other aligners](#4-baselines-and-other-aligners) with
`-t 1` (bowtie2: `-p 1`), the same `R1` and `R2`, and output to `/dev/null`.

---

## 7. Thread scaling

The speed of each configuration from 1 to 48 threads. Three disjoint samples of about 10 million pairs each, drawn with
`evaluation/scaling/sample_pairs.sh` (seed 20261023; see
[evaluation/README.md](evaluation/README.md#thread-scaling-samples)). Eight configurations were
measured: RosaSeed and RosaSeed-Rapid (each also in fast mode), BWA-MEM3 v0.15.1 (default and
`--fast`), strobealign 0.19.0 and minibwa 0.7. Each aligned each sample, as plain FASTQ, at 1, 2, 4,
8, 12, 16, 20, 24, 28, 32, 36, 40, 44 and 48 threads, with output to `/dev/null`; for example

```bash
for t in 1 2 4 8 12 16 20 24 28 32 36 40 44 48; do for s in 1 2 3; do
  /usr/bin/time -v -o time_rosaseed_t${t}_s$s.txt bin/bwa-mem3-rosaseed mem -t $t -k 19 \
      --rs-index idx/2step/ --rs-cap 2000 -R "$RG" idx/bm3/genome samples/s${s}_R1.fq samples/s${s}_R2.fq > /dev/null
done; done
```

Before each run the index files of the aligner were read into the page cache, so that every
thread count starts from the same state.

---

## 8. Variant calling accuracy

Each configuration aligns all HG002 reads with 24 threads (the run commands of steps 4 and 6 with
`-t 24`), and the output is converted to a sorted, chr-named BAM. DeepVariant 1.10.0 (12 shards)
then calls variants, and hap.py compares them with the truth set on the whole benchmark region,
the protein-coding genes and the CDS. F1 differences use `bootstrap_f1.py` with 1 Mb blocks, 1,000
replicates and seed 20261017.

Run it by following [evaluation/README.md](evaluation/README.md), sections
[Setup](evaluation/README.md#setup) and [Variant calling](evaluation/README.md#variant-calling), in
that order, with the binaries and indexes built in steps 3 to 5.

---

## 9. Read placement accuracy

`evaluation/simulation/simulate_art_pe.sh` produces the 50,148,391 simulated HG002 pairs once;
each configuration then aligns them with 24 threads and `evaluation/placement/evaluate_pe.py`
scores the output (`--expected-pairs 50148391`).

Run it by following [evaluation/README.md](evaluation/README.md), sections
[Setup](evaluation/README.md#setup), [Simulated reads](evaluation/README.md#simulated-reads) and
[Read placement](evaluation/README.md#read-placement), in that order.
