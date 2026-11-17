# RosaSeed

[![License](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Preprint](https://img.shields.io/badge/Preprint-bioRxiv-red.svg)](https://doi.org/10.64898/2026.09.20.753062)

RosaSeed is a configurable seeding framework for short-read DNA alignment. It replaces the
seeding stage of BWA-MEM3 and BWA-MEM2 and passes its seeds to their unchanged downstream stages:
chaining, Smith-Waterman extension and SAM output.

**What RosaSeed introduces**

- **An s-base FM index.** Each backward search step extends a seed by s bases (s = 1, 2 or 3).
  The index is built from the s phase-shifted s-base references of both strands with a standard
  BWT construction, and a k-mer jump table starts each search.
- **A primary seeding sweep (Phase A)** along one heuristically chosen strand of each read, which
  finds long, non-overlapping seeds through s-base extension and reference walking.
- **Supplementary seeding strategies** that seed the regions of the read Phase A left uncovered:
  fixed-pivot seeding (Phase B) or adaptive gap-directed seeding (Phase C), trading runtime
  against seed density.
- **Suffix array sampling for the s-base index.** The suffix array of the new index is stored at a
  configurable sampling rate (every 1st, 2nd, 4th or 8th row), a memory-speed trade-off.
- **Pre-chain seed filtering**, which keeps low-value seeds out of chaining and extension.

These options form a design space. The paper proposes RosaSeed (recommended), RosaSeed-Compact
(memory-limited systems) and RosaSeed-Rapid (speed), plus RosaSeed-FixedPivots and RosaSeed-3Base,
which isolate fixed-pivot seeding and 3-base symbols. On the full HG002 paired-end data set with
one thread, RosaSeed is 3.14× faster in seed processing and 1.89× faster from FASTQ to SAM than
BWA-MEM3, with variant-calling accuracy equal to or slightly higher than that of BWA-MEM3.

This repository contains the code used for the paper *RosaSeed: Fast and Accurate Short Read
Alignment Using a Configurable Seeding Strategy*: RosaSeed integrated with the downstream stages of
BWA-MEM3 and BWA-MEM2, the 1-step, 2-step and 3-step index builders, and the evaluation scripts.

**Which document to read**

| You want to | Read |
|---|---|
| install RosaSeed and align your own reads | this README, from [Before you start](#before-you-start) |
| check that an installation works | [example/README.md](example/README.md) (two minutes) |
| repeat the experiments of the paper | [REPRODUCE.md](REPRODUCE.md), which lists every step in order |
| look up index builder options, output files and memory | [index-builder/README.md](index-builder/README.md) |
| look up the accuracy evaluation scripts | [evaluation/README.md](evaluation/README.md) |

**Contents:** [Repository layout](#repository-layout) ·
[Variants](#variants) · [Before you start](#before-you-start) ·
[Step by step](#step-by-step-rosaseed-with-bwa-mem3) ·
[Other variants and BWA-MEM2](#other-variants-and-bwa-mem2) ·
[Build flags](#build-flags) · [Runtime options](#runtime-options) ·
[Reads and genomes](#reads-and-genomes) · [Reproducing the paper](#reproducing-the-paper) ·
[Citation](#citation) · [License](#license)

---

## Repository layout

```
RosaSeed-aligner/
├── rosaseed-bwa-mem3/      RosaSeed with the downstream stages of BWA-MEM3 v0.15.1 (all variants)
│   └── src/
│       ├── rosaseed/           2-step kernel (RosaSeed, RosaSeed-Rapid, RosaSeed-FixedPivots)
│       ├── rosaseed_compact/   1-step kernel (RosaSeed-Compact)
│       └── rosaseed_3step/     3-step kernel (RosaSeed-3Base)
├── rosaseed-bwa-mem2/      RosaSeed with the downstream stages of BWA-MEM2 v2.2.1 (same kernels)
├── index-builder/          builds the RosaSeed indexes (see index-builder/README.md)
│   ├── common/             tools shared by the three builders
│   ├── 1step/              RosaSeed-Compact index
│   ├── 2step/              RosaSeed, RosaSeed-Rapid and RosaSeed-FixedPivots index
│   └── 3step/              RosaSeed-3Base index
├── evaluation/             accuracy evaluation scripts (see evaluation/README.md)
│   ├── simulation/         ART 2x150 bp paired-end simulation of HG002 on T2T-CHM13v2.0
│   ├── placement/          read placement accuracy against the simulation truth
│   ├── variant_calling/    DeepVariant, hap.py (whole genome, protein-coding genes, CDS), bootstrap F1
│   └── scaling/            read-pair samples for the thread-scaling measurements
├── example/                a two-minute installation check on chromosome 21
├── REPRODUCE.md            commands for the experiments in the paper
└── LICENSE
```

`rosaseed-bwa-mem3/README.md` and `rosaseed-bwa-mem2/README-bwamem2.md` are the upstream READMEs of
BWA-MEM3 and BWA-MEM2; their build and index instructions do not cover RosaSeed. Use this file instead.

The seeding kernels and bridges are identical in `rosaseed-bwa-mem3/` and `rosaseed-bwa-mem2/`. Only the integration code
(`bwamem.cpp`, `fastmap.cpp`, `Makefile` and a few headers) differs.

---

## Variants

| Variant (paper name) | Preset | Index | BWA-MEM3 | BWA-MEM2 |
|---|---|---|---|---|
| RosaSeed | `rosaseed` | 2-step | yes | yes |
| RosaSeed-Rapid | `rapid` | 2-step | yes | no |
| RosaSeed-FixedPivots | `fixedpivots` | 2-step | yes | yes |
| RosaSeed-Compact | `compact` | 1-step | yes | yes |
| RosaSeed-3Base | `3step` | 3-step | yes | yes |

A preset is a named set of build flags: the configuration measured in the paper. Every flag can
also be set by hand (see [Build flags](#build-flags)); presets are a convenience, not a limit.

Peak memory of the aligner on HG002 (2x250 bp, 437.9 million reads, T2T-CHM13v2.0, one thread):

| Variant | RosaSeed index files loaded | BWA-MEM3 | BWA-MEM2 |
|---|---|---|---|
| RosaSeed | 42.6 GiB | 43.6 GiB | 49.4 GiB |
| RosaSeed-Rapid | 42.6 GiB | 43.6 GiB | |
| RosaSeed-FixedPivots | 42.6 GiB | 43.6 GiB | 49.4 GiB |
| RosaSeed-Compact | 18.9 GiB | 19.9 GiB | 25.6 GiB |
| RosaSeed-3Base | 135.7 GiB | 136.7 GiB | 142.5 GiB |

With BWA-MEM2, RosaSeed also loads the BWA-MEM2 index files `.0123` and `.pac` (6.5 GiB for
T2T-CHM13v2.0); with BWA-MEM3 it loads only `.pac` and the sequence names.

---

## Before you start

### Two directories

All instructions use two directories. Set them once in your shell:

```bash
RS=$HOME/RosaSeed-aligner   # where you clone this repository
W=/data/rosaseed_work       # a work directory on a disk with enough free space (see below)
```

The repository holds only code. Genomes, indexes, reads and alignments go in `$W`, and every
command below is run from `$W` (`cd "$W"`), calling the programs by their path under `$RS`. Any
other locations work; only these two variables change. Shell variables last only for the current
terminal: set them again in a new one, or add the two lines to `~/.bashrc`.

### Hardware

Linux on x86-64. The BWA-MEM3 build requires AVX2 (any Intel or AMD processor from about 2015 on).
For the human genome (T2T-CHM13v2.0, 3.1 Gbp), approximately:

| Step | RAM | Disk |
|---|---|---|
| RosaSeed 2-step index (`-j 14`) | about 53 GiB | about 121 GiB while building, about 103 GiB afterwards |
| BWA-MEM3 index | about 70 GiB | about 10 GiB |
| aligning with RosaSeed (using the downstream stages of BWA-MEM3) | 44 GiB with 1 thread, 49 GiB with 24, 54 GiB with 48 | the output SAM, about 1.3 GB per million read pairs of 250 bp |

The memory of each variant is in the table above. For the other indexes, see
[index-builder/README.md](index-builder/README.md).

### Software

| Needed for | Packages (Debian/Ubuntu names) |
|---|---|
| building RosaSeed with BWA-MEM3 | GCC 15 or newer, or Clang 19 or newer; `make git cmake pkg-config autoconf automake autoconf-archive libtool zlib1g-dev libdeflate-dev` |
| building RosaSeed with BWA-MEM2 | GCC (tested with 15.2), `make zlib1g-dev` |
| the index builders | `gcc make git python3 python3-numpy zlib1g-dev`, and network access (the builders download gsufsort) |
| evaluation and reproduction | listed in [evaluation/README.md](evaluation/README.md#tools) and [REPRODUCE.md](REPRODUCE.md) |

```bash
sudo apt-get install build-essential git cmake pkg-config autoconf automake autoconf-archive \
    libtool zlib1g-dev libdeflate-dev python3 python3-numpy curl
```

**Compiler version.** The BWA-MEM3 build stops with `unsupported compiler` if the compiler is
older than GCC 15 or Clang 19. Check with `g++ --version`. Many distributions ship an older GCC
(Ubuntu 24.04 has GCC 13); install a newer one next to it and name both the C and the C++
compiler when building:

```bash
# Ubuntu 24.04, for example
sudo apt-get install software-properties-common      # provides add-apt-repository
sudo add-apt-repository ppa:ubuntu-toolchain-r/test && sudo apt-get install gcc-15 g++-15
make -C "$RS/rosaseed-bwa-mem3" -j 8 CXX=g++-15 CC=gcc-15 PRESET=rosaseed     # instead of CXX=g++
# or Clang with its OpenMP runtime: sudo apt-get install clang-19 libomp-19-dev
make -C "$RS/rosaseed-bwa-mem3" -j 8 CXX=clang++-19 CC=clang-19 PRESET=rosaseed
```

**Other tools.** All scripts call external programs (samtools, bcftools, hap.py, ...) by name, so
those must be on your `PATH`; for a tool installed elsewhere, run
`export PATH=/its/bin/directory:$PATH` or activate its conda environment first. The only tool
given by path is gsufsort, through the index builders' `-g` option.

---

## Step by step: RosaSeed with BWA-MEM3

### 1. Get the code

```bash
git clone --recursive https://github.com/smgandhi-18/RosaSeed-aligner.git "$RS"
```

`--recursive` also fetches the libraries BWA-MEM3 includes under `rosaseed-bwa-mem3/ext/`. If you
cloned without it, run `git -C "$RS" submodule update --init --recursive`. The "Download ZIP"
archive from GitHub does not contain these libraries and cannot be built.

### 2. Build the aligner

```bash
make -C "$RS/rosaseed-bwa-mem3" -j 8 CXX=g++ PRESET=rosaseed
mkdir -p "$W/bin" && cp "$RS/rosaseed-bwa-mem3/bwa-mem3" "$W/bin/bwa-mem3-rosaseed"
```

This takes a few minutes. With g++ the Makefile prints a note that Clang builds are faster; it is
not an error. The binary is `$RS/rosaseed-bwa-mem3/bwa-mem3`. Copying it under a preset-specific
name keeps it when you later build another preset in the same directory.

**Check the installation** (optional, about two minutes): the [example](example/README.md) runs the
whole pipeline on human chromosome 21 with 10,000 read pairs and reports how many were placed
correctly.

```bash
cd "$W"
"$RS/example/run_example.sh" bin/bwa-mem3-rosaseed
```

### 3. Get a reference genome

Any genome FASTA works, as long as it is **uncompressed** (decompress `.fa.gz` / `.fna.gz` files
with `gunzip -k` first). The paper uses T2T-CHM13v2.0 without the mitochondrial genome; the
download command and its checksum are in [REPRODUCE.md](REPRODUCE.md#2-data). Build both indexes
below from this same file.

```bash
cd "$W"
cp /path/to/your_genome.fa genome.fna     # or: ln -s /path/to/your_genome.fa genome.fna
```

The instructions call the reference `genome.fna`.

### 4. Build the BWA-MEM3 index

BWA-MEM3 needs its own index for chaining, extension and the SAM header.

```bash
mkdir -p idx/bm3
bin/bwa-mem3-rosaseed index -p idx/bm3/genome -t 8 genome.fna
```

For the human genome this took 3 minutes with 24 threads (`-t 24`) and writes about 10 GiB
(`idx/bm3/genome.amb .ann .pac .bwt.2bit.64`). It needs about 70 GiB of RAM; `--max-memory` and
`--tmp-dir` control memory and scratch space (`bwa-mem3 index` with no arguments lists all
options). In RosaSeed mode the aligner reads only `.amb`, `.ann` and `.pac` of this index; the
FM-index in `.bwt.2bit.64` is used by plain BWA-MEM3 only.

### 5. Build the RosaSeed index

```bash
"$RS/index-builder/2step/build_2step_pipeline.sh" -j 14 -o idx/2step genome.fna
```

The builder compiles its tools and downloads gsufsort into the repository on the first run (so
`$RS` must be writable), then prints each of its 15 stages. For the human genome it runs for about
45 minutes and needs about 150 GiB of free disk in `$W` while it runs. Use a separate output directory for each
index type (`idx/2step`, `idx/1step`, `idx/3step`): their file names overlap. Details, options
and the list of output files are in [index-builder/README.md](index-builder/README.md).

### 6. Align

```bash
bin/bwa-mem3-rosaseed mem -t 24 -k 19 --rs-index idx/2step/ --rs-cap 2000 \
    idx/bm3/genome reads_R1.fq.gz reads_R2.fq.gz > out.sam
```

- `idx/bm3/genome` is the BWA-MEM3 index prefix from step 4; `--rs-index` is the RosaSeed index
  directory from step 5.
- Reads may be gzipped or plain FASTQ; for single-end reads give one file.
- The usual BWA-MEM options apply (`-R` read group, `-o` output file, ...).

RosaSeed is active when stderr shows

```
* RosaSeed in-process mode: loading RosaSeed index
[INFO] RosaSeed core index loaded successfully
```

If these lines are missing, the binary was built without a preset or `ROSASEED=1` and is
plain BWA-MEM3 or BWA-MEM2.

---

## Other variants and BWA-MEM2

### Build

**BWA-MEM3.** As in step 2, with another preset:

```bash
make -C "$RS/rosaseed-bwa-mem3" -j 8 CXX=g++ PRESET=<preset>
cp "$RS/rosaseed-bwa-mem3/bwa-mem3" "$W/bin/bwa-mem3-<preset>"
```

The Makefile records the flags of the last build and recompiles everything when they change, so
presets can be switched without `make clean`. The paper's binaries were built with
`make arch=avx2 CXX=g++ PRESET=<preset>`.

**BWA-MEM2.** Object files are not rebuilt when flags change, so always run `make clean`
first:

```bash
make -C "$RS/rosaseed-bwa-mem2" clean
make -C "$RS/rosaseed-bwa-mem2" -j 8 arch=native CXX=g++ PRESET=<preset>
cp "$RS/rosaseed-bwa-mem2/bwa-mem2" "$W/bin/bwa-mem2-<preset>"
```

`arch=native` builds for the processor of the build machine; `arch=avx2` builds a binary that
also runs on other AVX2 machines.

### Indexes

| Variant | RosaSeed index | Builder command (from `$W`) |
|---|---|---|
| RosaSeed, Rapid, FixedPivots | 2-step, 14 nt jump table | `"$RS/index-builder/2step/build_2step_pipeline.sh" -j 14 -o idx/2step genome.fna` |
| Compact | 1-step, 15 nt jump table | `"$RS/index-builder/1step/build_compact_pipeline.sh" -j 15 -o idx/1step genome.fna` |
| 3Base | 3-step, 15 nt jump table | `"$RS/index-builder/3step/build_3step_pipeline.sh" -j 15 -o idx/3step genome.fna` |

Without `-j`, the 1-step and 2-step builders write both the 14 nt and the 15 nt table, which serves
every preset.

RosaSeed with BWA-MEM2 needs a BWA-MEM2 index. Building it needs about 28 GB of RAM per Gbp of genome
(about 87 GB for the human genome; BWA-MEM2 README):

```bash
mkdir -p idx/bm2
bin/bwa-mem2-<preset> index -p idx/bm2/genome genome.fna
```

### Runtime arguments used in the paper

| Preset | Index | `mem` arguments |
|---|---|---|
| `rosaseed` | 2-step | `-k 19 --rs-index idx/2step/ --rs-cap 2000` |
| `rapid` | 2-step | `-k 19 --rs-index idx/2step/ --rs-cap 200` |
| `fixedpivots` | 2-step | `-k 19 --rs-index idx/2step/ --rs-cap 2000 --rs-pivots-b 3` |
| `compact` | 1-step | `-k 19 --rs-index idx/1step/ --rs-cap 5000` |
| `3step` | 3-step | `-k 19 --rs-index idx/3step/ --rs-cap 2000 --rs-pivots-b 3` |

Fast mode (BWA-MEM3 only) adds `--fast -y 20` to these arguments. `--rs-pivots-b` takes
effect only with Phase B (`fixedpivots`); it is listed for `3step` because the paper's runs passed
it, and 3 is its default. The BWA-MEMx index prefix
follows the arguments: `idx/bm3/genome` for BWA-MEM3, `idx/bm2/genome` for BWA-MEM2.

### Presets

| Preset | Flags |
|---|---|
| `rosaseed` | `-DLOAD_JTABLE_14nt -DENABLE_F_RC_CHOICE -DSA_COMPRESSION_FACTOR_POWER=1 -DGAPFILL_ALWAYS_RUN_BOTH_STRANDS -DGAPFILL_EARLY_EXIT -DROSASEED_PRECHAIN_SINGLETON_SUPPRESS -DROSASEED_PRECHAIN_TRIGGER=200 -DROSASEED_PRECHAIN_WEAK_LEN=60` |
| `rapid` | as `rosaseed`, with `-DROSASEED_PRECHAIN_TRIGGER=25 -DROSASEED_PRECHAIN_WEAK_LEN=80` |
| `fixedpivots` | `-DLOAD_JTABLE_14nt -DENABLE_F_RC_CHOICE -DSA_COMPRESSION_FACTOR_POWER=1 -DENABLE_PHASE_II -DROSASEED_PRECHAIN_SINGLETON_SUPPRESS -DROSASEED_PRECHAIN_TRIGGER=200 -DROSASEED_PRECHAIN_WEAK_LEN=60 -DROSASEED_PRECHAIN_USE_ABUNDANCE -DROSASEED_PRECHAIN_ABUNDANCE=500` |
| `compact` | `ROSASEED_1STEP=1` with `-DLOAD_JTABLE_15nt -DENABLE_F_RC_CHOICE -DSA_COMPRESSION_FACTOR_POWER=3 -DGAPFILL_EARLY_EXIT -DROSASEED_PRECHAIN_SINGLETON_SUPPRESS -DROSASEED_PRECHAIN_TRIGGER=200 -DROSASEED_PRECHAIN_WEAK_LEN=60 -DROSASEED_PRECHAIN_USE_ABUNDANCE -DROSASEED_PRECHAIN_ABUNDANCE=500` |
| `3step` | `ROSASEED_3STEP=1` with `-DENABLE_F_RC_CHOICE -DSA_COMPRESSION_FACTOR_POWER=0 -DGAPFILL_ALWAYS_RUN_BOTH_STRANDS -DGAPFILL_EARLY_EXIT -DROSASEED_PRECHAIN_SINGLETON_SUPPRESS -DROSASEED_PRECHAIN_TRIGGER=200 -DROSASEED_PRECHAIN_WEAK_LEN=60` |

With BWA-MEM2 every preset also sets `-DROSASEED_USE_REP_BASES` (see
[MAPQ](#mapq-frac_rep)); with BWA-MEM3 this is the default behaviour.

---

## Build flags

### Selecting flags without a preset

| | BWA-MEM3 | BWA-MEM2 |
|---|---|---|
| 2-step kernel | `make ROSASEED=1 ROSASEED_FLAGS="..."` | `make ROSASEED=1 ROSASEED_FLAGS="..."` |
| 1-step kernel | add `ROSASEED_1STEP=1` | add `ROSASEED_1STEP=1` |
| 3-step kernel | add `ROSASEED_3STEP=1` | add `ROSASEED_3STEP=1` |
| flags when `ROSASEED_FLAGS` is not given | the preset of that kernel | none: no pre-chain filter, frac_rep = 0, and the kernel defaults (2-step: 14 nt jump table, every 2nd SA row; 1-step: 14 nt, every row; 3-step: 15 nt, every row) |
| add flags to a preset | `EXTRA_CXXFLAGS="..."` | `CPPFLAGS_EXTRA="..."` |

`ROSASEED_FLAGS` replaces the preset's flags. Without `ROSASEED=1` (or a preset) the build is
unmodified BWA-MEM3 or BWA-MEM2. Do not set `CPPFLAGS` on the command line: it overrides the Makefile's own
`CPPFLAGS` additions, including the one that enables RosaSeed.

To change the jump table or the suffix-array sampling, give the complete flag set with
`ROSASEED_FLAGS` rather than adding a second value to a preset: two `LOAD_JTABLE_*` flags in one
build are not detected and make the aligner read the wrong table.

### Jump table

Exactly one per build of the 1-step and 2-step kernels. The 3-step kernel always uses 15 nt.

| Flag | k-mer | Table size |
|---|---|---|
| `-DLOAD_JTABLE_14nt` | 14 nt | 2 GiB |
| `-DLOAD_JTABLE_15nt` | 15 nt | 8 GiB |
| `-DLOAD_JTABLE_16nt` | 16 nt | 32 GiB |

The table must have been built with the matching `-j` option of the index builder.

### Suffix array sampling

| Flag | Rows sampled | SA files loaded (T2T-CHM13v2.0) |
|---|---|---|
| `-DSA_COMPRESSION_FACTOR_POWER=0` | every row | 29.0 GiB |
| `-DSA_COMPRESSION_FACTOR_POWER=1` | every 2nd | 14.5 GiB |
| `-DSA_COMPRESSION_FACTOR_POWER=2` | every 4th | 7.3 GiB |
| `-DSA_COMPRESSION_FACTOR_POWER=3` | every 8th | 3.6 GiB |

The builders write all four sampling rates; the flag selects which pair of files is loaded.
Unsampled rows are reached by LF steps.

### Seeding

| Flag | Effect |
|---|---|
| `-DENABLE_F_RC_CHOICE` | At the first pivot of a read, look up both the read and its reverse complement and seed the strand with the narrower interval. Without it, the forward strand is used. |
| `-DENABLE_PHASE_II` | Supplementary seeding by fixed pivots (Phase B, RosaSeed-FixedPivots) instead of the default gap-directed search (Phase C). |
| `-DGAPFILL_ALWAYS_RUN_BOTH_STRANDS` | Phase C searches every gap on both strands. |
| `-DGAPFILL_EARLY_EXIT` | Phase C stops searching a gap once it is covered by a sufficient seed. |
| `-DTRY_FOUR_CASES_ON_FAIL` | 2-step and 3-step kernels, Phases A and B: when a backward step over a symbol fails, retry with the other left bases, so the seed can still extend by the symbol's right base. |
| `-DRS_BATCH=N` | Reads seeded together in Phase A (default 32). |
| `-DRS_BATCH_MAX_READ_LEN=N` | Longest read accepted (default 251). A longer read stops the aligner with an error. |

### Pre-chain filter

Drops short seeds of reads that have many chains. With BWA-MEM2 it applies only to a seed
that cannot join an existing chain and would start a new one; with BWA-MEM3 it applies to
every short seed before chaining, including seeds that would join an existing chain.

| Flag | Effect |
|---|---|
| `-DROSASEED_PRECHAIN_SINGLETON_SUPPRESS` | Enables the filter (SSF). |
| `-DROSASEED_PRECHAIN_TRIGGER=N` | The filter is active once the read has more than `N` chains (default 200). |
| `-DROSASEED_PRECHAIN_WEAK_LEN=N` | Seeds shorter than `N` nt may be dropped (default 60). |
| `-DROSASEED_PRECHAIN_USE_ABUNDANCE` | SSF+A: a short seed is dropped only if it also has at least `ROSASEED_PRECHAIN_ABUNDANCE` occurrences. |
| `-DROSASEED_PRECHAIN_ABUNDANCE=N` | Occurrence threshold of SSF+A (default 500). |

### MAPQ (frac_rep)

| Flag | BWA-MEM3 | BWA-MEM2 |
|---|---|---|
| (none) | frac_rep from the bases of seeds Phase A discards as repetitive | frac_rep = 0 |
| `-DROSASEED_USE_REP_BASES` | same as none | frac_rep from Phase A's repetitive bases |
| `-DROSASEED_NO_FRACREP` | frac_rep = 0 | no effect; for frac_rep = 0 build without `-DROSASEED_USE_REP_BASES` (give `ROSASEED_FLAGS` without it) |
| `-DROSASEED_APPROX_FRAC_REP` | counts query intervals with more than `-c` materialised hits; since materialisation is capped at `-c`, this gives frac_rep = 0 | same as with BWA-MEM3 |

### Diagnostics

These write to stderr and do not change the alignments.

| Flag | Output |
|---|---|
| `-DROSASEED_PER_READ_STATS` | `[PRS]` per read: Smith-Waterman pairs and fast-path hits |
| `-DROSASEED_PRECHAIN_OCC_STATS` | `[RS_OCC_STATS]` occurrence histogram of the seeds the pre-chain filter considers |
| `-DROSASEED_CHAIN_STATS` | `[RS_CHAIN_RAW]`, `[RS_CHAIN_FLT]` and (BWA-MEM3 only) `[RS_CHAIN_CAP]` chain counts |
| `-DROSASEED_CHAIN_QUAL_STATS` | `[CHNQ]` per read after chain filtering |
| `-DROSASEED_CHAIN_DISTRIBUTION_STATS` | `[RSCSTAT2]` per read before chain filtering |
| `-DENABLE_COUNTERS` | seeding event counters |
| `-DDEBUG_MODE`, `-DDEBUG_MODE_P2`, `-DDEBUG_GAPFILL`, `-DDEBUG_SANITY`, `-DDEBUG_ROSASEED_INPROCESS_MODE`, `-DDEBUG_SA_DECOMP`, `-DDEBUG_3STEP_COORDS`, `-DDEBUG_RS3_SEQCHECK`, `-DDEBUG_RS3_MAT`, `-DDEBUG_RS3_MAT_BRIDGE` | debugging output of the kernels and bridges |
| `-DROSASEED_STREAM_STDIN` | requires `-t 1`; no other effect |

---

## Runtime options

The RosaSeed options of `mem`. BWA-MEM2 lists them in `bwa-mem2 mem` help; BWA-MEM3
accepts them but does not list them.

| Option | Default | Effect |
|---|---|---|
| `--rs-index <dir>` | required | RosaSeed index directory. |
| `--rs-cap N` | 2000 | Phase A skips a seed whose suffix-array interval is wider than `N`; its bases count as repetitive for MAPQ. |
| `--rs-pivots-b N` | 3 | Number of fixed pivots in Phase B (`ENABLE_PHASE_II`). |
| `--rs-gap N` | 5 | Phase C searches uncovered read regions of at least `N` bases. |
| `--rs-gap-step N` | 4 | Spacing of Phase C pivots inside a gap (halved in gaps no longer than `k + 1`). |
| `-k N` | 19 | Minimum seed length in Phase A; Phases B and C use `k + 1`. |
| `-c N` | 500 | Maximum suffix-array positions materialised per seed. |
| `-t N` | 1 | Threads. Each thread runs the full seeding pipeline. |

All other options are those of BWA-MEM3 or BWA-MEM2.

---

## Reads and genomes

- Reads may contain `N`; seeding stops at an `N` and continues past it. Read lengths may vary
  within a file, up to `RS_BATCH_MAX_READ_LEN` (251 by default).
- The reference FASTA must be uncompressed. Non-ACGT bases in it are replaced with `A` by the
  index builders, keeping coordinates.
- The RosaSeed index and the BWA-MEMx index must be built from the same FASTA file. The aligner does
  not check this.

### Genome size limits

Suffix-array values are stored in 33 bits, so the reference must be shorter than 2^32 bp
(4.29 Gbp). A k-mer may occur at most 536,870,911 times. The builders and the aligner check these
limits and stop with an error naming the value.

---

## Reproducing the paper

[REPRODUCE.md](REPRODUCE.md) lists the data, the commands of every measurement in the paper, and
the exact versions of the other aligners. The accuracy scripts are described in
[evaluation/README.md](evaluation/README.md).

---

## Citation

> Gandhi, S., Cockburn, B. F. (2026). RosaSeed: Faster and Accurate Short Read Alignment Using a
> Configurable Seeding Strategy. bioRxiv. https://doi.org/10.64898/2026.09.20.753062

Please also cite BWA-MEM2:

> Vasimuddin Md, Sanchit Misra, Heng Li, Srinivas Aluru. Efficient Architecture-Aware Acceleration
> of BWA-MEM for Multicore Systems. IEEE IPDPS 2019.

and BWA-MEM3 v0.15.1 (https://github.com/fg-labs/bwa-mem3) when using RosaSeed with BWA-MEM3. The index
builders use gsufsort to build the suffix array and BWT; if you build indexes, please also cite:

> Louza FA, Telles GP, Gog S, Prezza N, Rosone G. gsufsort: constructing suffix arrays, LCP arrays and
> BWTs for string collections. Algorithms Mol Biol 15, 18 (2020). https://doi.org/10.1186/s13015-020-00177-y

---

## License

RosaSeed: MIT License, Copyright (c) 2026 Shyama Gandhi, Bruce F. Cockburn, University of Alberta.
See [LICENSE](LICENSE).

RosaSeed builds on the following software, each under its own license:

| Software | Used for | License |
|---|---|---|
| [BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2) | downstream stages (`rosaseed-bwa-mem2/`) | MIT |
| [safestringlib](https://github.com/intel/safestringlib) | included with BWA-MEM2 (`rosaseed-bwa-mem2/ext/`) | MIT |
| [BWA-MEM3](https://github.com/fg-labs/bwa-mem3) v0.15.1 | downstream stages (`rosaseed-bwa-mem3/`) | MIT |
| [htslib](https://github.com/samtools/htslib) | included with BWA-MEM3 (`rosaseed-bwa-mem3/ext/`) | MIT/Expat; `cram/`: Modified 3-Clause BSD |
| [mimalloc](https://github.com/microsoft/mimalloc) | included with BWA-MEM3 | MIT |
| [zlib-ng](https://github.com/zlib-ng/zlib-ng) | included with BWA-MEM3 | zlib |
| [libsais](https://github.com/IlyaGrebnov/libsais) | included with BWA-MEM3 | Apache-2.0 |
| [sse2neon](https://github.com/DLTcollab/sse2neon) | included with BWA-MEM3 | MIT |
| [pdqsort](https://github.com/orlp/pdqsort) | included with BWA-MEM3 | zlib |
| [doctest](https://github.com/doctest/doctest) | included with BWA-MEM3 (unit tests) | MIT |
| [gsufsort](https://github.com/felipelouza/gsufsort) | suffix array and BWT construction; downloaded by the index builders, not included | GPL-3.0 |
| [zlib](https://zlib.net) and [libdeflate](https://github.com/ebiggers/libdeflate) | compressed input; system libraries | zlib; MIT |

The license text of each included library is in its directory.
