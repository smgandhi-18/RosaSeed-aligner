# RosaSeed index builders

Reference for the three index builders. To build your first index, follow the step-by-step guide in
the main [README](../README.md#step-by-step-rosaseed-with-bwa-mem3); to build the paper's
indexes, follow [REPRODUCE.md](../REPRODUCE.md#5-rosaseed-indexes).

Each builder takes an uncompressed genome FASTA and writes a complete RosaSeed index into one
directory, which is what the aligner's `--rs-index` option points to.

| Builder | Variants | Text indexed |
|---|---|---|
| `2step/build_2step_pipeline.sh` | RosaSeed, RosaSeed-Rapid, RosaSeed-FixedPivots | base-16 symbols (2 nt), forward and reverse complement in both phases |
| `1step/build_compact_pipeline.sh` | RosaSeed-Compact | bases, forward and reverse complement |
| `3step/build_3step_pipeline.sh` | RosaSeed-3Base | base-64 symbols (3 nt), forward and reverse complement in all three phases |

```
index-builder/
├── common/      preprocess_genome.c, convert_sa_to_bin_CF.c, rss_monitor.py (shared tools)
├── 1step/       build_compact_pipeline.sh, src/
├── 2step/       build_2step_pipeline.sh, src/
└── 3step/       build_3step_pipeline.sh, src/
```

## Requirements

```bash
sudo apt install gcc make git python3 python3-numpy zlib1g-dev
```

On the first run each builder compiles its C tools next to its script and downloads and compiles
[gsufsort](https://github.com/felipelouza/gsufsort) (commit `979712f`, the version used for the
paper) into `tools/` beside the script. This needs network access and write access to the
repository directory. To use a gsufsort binary you already have, give its path with `-g`.

gsufsort is by Felipe A. Louza, Guilherme P. Telles, Simon Gog, Nicola Prezza and Giovanna Rosone,
under GPL-3.0; it is downloaded, not included in this repository. If you build indexes, please cite:

> Louza FA, Telles GP, Gog S, Prezza N, Rosone G. gsufsort: constructing suffix arrays, LCP arrays and
> BWTs for string collections. Algorithms Mol Biol 15, 18 (2020). https://doi.org/10.1186/s13015-020-00177-y

## Running a builder

Run the builder from your work directory and give the output directory with `-o` (relative or
absolute). With `RS` and `W` as in the main [README](../README.md#two-directories):

```bash
cd "$W"
"$RS/index-builder/2step/build_2step_pipeline.sh" -j 14 -o idx/2step genome.fna
"$RS/index-builder/1step/build_compact_pipeline.sh" -j 15 -o idx/1step genome.fna
"$RS/index-builder/3step/build_3step_pipeline.sh" -o idx/3step genome.fna
```

- The FASTA must be uncompressed; a gzipped file is refused. Decompress it with `gunzip -k`.
- Give each index type its own output directory. The 1-step and 2-step indexes use the same file
  names, so building one into the other's directory overwrites it.
- Without `-o` the index is written inside the repository: `2step/index/<genome>/`,
  `1step/index/<genome>_compact/` or `3step/index/<genome>_3step/`.
- The builders print each stage and stop at the first error with a `[FAIL]` line. The 1-step and
  2-step builders end with the measured peak memory of the build.

Options (`-h` prints them):

```
  -o <dir>   output directory
  -g <path>  gsufsort-64 binary
  -k         keep the uncompressed suffix array (.8.sa) after the sampled files are written
  -j <k>     jump table sizes: 14, 15, 16, all, or two of them (14,15 14,16 15,16);
             default 14,15. The 3-step builder supports only 15.
  -r         (3-step only) resume: reuse stages whose output exists with the expected size
  -h         help
```

Non-ACGT characters in the FASTA are replaced with `A`, so coordinates are unchanged. All four
suffix-array sampling rates are written; the aligner's `-DSA_COMPRESSION_FACTOR_POWER` selects
which pair it loads, and its `-DLOAD_JTABLE_*` flag must name a table that was built.

The genome must be shorter than 2^32 bp and no k-mer may occur more than 536,870,911 times; the
builders check both and stop with an error.

## Resources (T2T-CHM13v2.0, 3.1 Gbp)

| Builder | Peak RAM | Peak disk | Disk afterwards | Time |
|---|---|---|---|---|
| 2-step, `-j 14,15` | 52.3 GiB | 120.8 GiB | 111.0 GiB | 45 min |
| 1-step, `-j 14,15` | 52.3 GiB | 114.8 GiB | 86.2 GiB | 43 min |
| 3-step, `-j 15` | 52.3 GiB; 110.1 GiB counting the files the jump-table stage memory-maps | 181.5 GiB | 181.5 GiB | 44 min |

Measured on an AMD Ryzen Threadripper PRO 5965WX. The suffix array and BWT are built by gsufsort
in one thread; it is the longest (21 to 27 minutes) and most memory-hungry stage. Leaving out a
jump table saves its size on disk (2 GiB for 14 nt, 8 GiB for 15 nt) and 2 to 11 minutes; a 16 nt
table adds 32 GiB.

## Output files (T2T-CHM13v2.0)

Files the aligner loads:

| File | 1-step | 2-step | 3-step |
|---|---|---|---|
| occurrence table | `cp_occ_compact.bin`, 5.81 GiB | `cp_occ_full.bin`, 23.23 GiB | `cp_occ_full_3step.bin`, 92.90 GiB |
| packed reference | `ref4_packed.bin`, 1.45 GiB | `ref16_packed.bin`, 2.90 GiB | `ref64_packed.bin`, 5.81 GiB |
| C vector | in `cp_occ_compact.bin` | `c_vector.txt` | `c_vector.txt` |
| jump table, 14 nt | `jumptable_14nt.bin`, 2.00 GiB | `jumptable_14nt.bin`, 2.00 GiB | |
| jump table, 15 nt | `jumptable_15nt.bin`, 8.00 GiB | `jumptable_15nt.bin`, 8.00 GiB | `jumptable_15nt.bin`, 8.00 GiB |
| jump table, 16 nt | `jumptable_16nt.bin`, 32.00 GiB | `jumptable_16nt.bin`, 32.00 GiB | |

Suffix array, the same in all three indexes (low 32 bits and bits 32 to 39 of each sampled value):

| Sampling | `sa_ls_word_cfN.bin` | `sa_ms_byte_cfN.bin` |
|---|---|---|
| every row (`cf1`) | 23.23 GiB | 5.81 GiB |
| every 2nd (`cf2`) | 11.61 GiB | 2.90 GiB |
| every 4th (`cf4`) | 5.81 GiB | 1.45 GiB |
| every 8th (`cf8`) | 2.90 GiB | 0.73 GiB |

The aligner loads one pair. The others may be deleted if you will only use one sampling rate.

The builders also leave intermediate files in the output directory, which the aligner does not
read: the cleaned genome (`<genome>_clean.txt`), the derived text (`<genome>_2step_ref*.txt`,
`<genome>_compact_ref.txt` or `<genome>_3step_ref.txt` and `_3step_sl.txt`) and its BWT (`.bwt`),
together about 15 to 21 GiB for the human genome. They can be deleted once the build has finished,
unless you want to resume a 3-step build with `-r`.
