# Evaluation

Reference for the scripts behind the accuracy results of the paper. To reproduce those results,
start from [REPRODUCE.md](../REPRODUCE.md), which says when to run each section below.

```
evaluation/
├── simulation/        ART 2x150 bp paired-end reads from the HG002 haplotypes, with the true alignment of every read
├── placement/         read placement accuracy of an aligner's output on the simulated reads
├── variant_calling/   BAM preparation, DeepVariant, hap.py and the block bootstrap of F1 differences
├── scaling/           random read-pair samples for the thread-scaling measurements
└── hg002_reads.md5    checksums of the 34 HG002 read files (REPRODUCE.md, step 2)
```

## Setup

The commands use the two directories of the main [README](../README.md#two-directories): `RS`, the
repository, and `W`, the work directory where data and results go. Every command is run from `$W`.
The data files are those of [REPRODUCE.md](../REPRODUCE.md#2-data); the reference keeps its RefSeq
accession names (NC_060925.1 ... NC_060948.1, 24 contigs, no chrM), as the aligners use it.

```bash
cd "$W"
E=$RS/evaluation
REF=genome.fna                                  # T2T-CHM13v2.0 without chrM, indexed with samtools faidx
T=CHM13v2.0_HG2-T2TQ100-V1.1_smvar              # truth set prefix: $T.vcf.gz, $T.vcf.gz.tbi, $T.benchmark.bed
GFF=GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz
MAP=$E/variant_calling/accession_to_chr.tsv     # RefSeq accession -> chr1 ... chrY
```

Every script prints its usage when run without arguments.

### Tools

The scripts call these programs by name, so each must be on your `PATH` (add its directory with
`export PATH=/its/bin:$PATH`, or activate its conda environment).

Versions on the machine used for the paper (Ubuntu 26.04 LTS); other recent versions should work,
except where the exact version matters for reproducing a file bit for bit (marked *).

| Tool | Version | Needed for | Install (Ubuntu package or bioconda) |
|---|---|---|---|
| samtools | 1.22.1 | all sections | `sudo apt install samtools` |
| python3 | 3.14 | all sections | `sudo apt install python3` |
| pysam, numpy (python3) | 0.23.3, 2.3.5 | pysam: read placement; numpy: bootstrap | `sudo apt install python3-pysam python3-numpy` |
| bedtools | 2.31.1 | gene regions | `conda install -c bioconda bedtools=2.31.1` |
| Docker | 29.1.3 | DeepVariant | `sudo apt install docker.io`; your user must be allowed to run `docker` (`sudo usermod -aG docker $USER`, then log in again). The image `google/deepvariant:1.10.0` is downloaded on first use (7 GB). |
| hap.py with rtg-tools | 0.3.15, 3.13 | variant calling accuracy | `micromamba create -n happy -c conda-forge -c bioconda hap.py=0.3.15 rtg-tools=3.13` (conda works the same way) |
| bcftools | 1.22 * | read simulation | `sudo apt install bcftools` |
| ART_Illumina | 2.5.8 * | read simulation | `sudo apt install art-nextgen-simulation-tools`, or `conda install -c bioconda art=2016.06.05` |
| pigz, openssl, GNU coreutils | 2.8, any, any * | read simulation | `sudo apt install pigz openssl` |
| mawk | 1.3.4 20260129 * | scaling samples | `sudo apt install mawk` (`mawk -W version` shows the version) |

hap.py runs under Python 2.7 and needs its own environment: run `micromamba activate happy` before
`run_happy.sh`, and `micromamba deactivate` afterwards; the other scripts use the system python3.
In a shell where micromamba has not been set up, run `eval "$(micromamba shell hook -s bash)"`
first.

## Thread-scaling samples

`sample_pairs.sh` draws three disjoint random samples of read pairs in one pass, keeping mates
together. The 17 HG002 chunk pairs (REPRODUCE.md, step 2) are in `$W/reads/`:

```bash
pairs=(); for i in $(seq -w 1 17); do
  pairs+=("reads/D1_S1_L001_R1_0$i.fastq.gz:reads/D1_S1_L001_R2_0$i.fastq.gz")
done
"$E/scaling/sample_pairs.sh" samples 20261023 $(python3 -c 'print(10000000 / 218962794)') "${pairs[@]}"
```

It reads the 17 pairs in parallel and writes `samples/s1_R1.fq`, `s1_R2.fq`, `s2_...`, `s3_...`,
plain FASTQ, 31 GB in total. The paper's samples have 9,999,464, 9,998,390 and 10,005,030 pairs;
the script prints the counts and checks that the mates match. The draw uses mawk's random number
generator, so the same samples are produced only with the same mawk version.

## Simulated reads

`simulate_art_pe.sh` builds the two HG002 haplotypes from the truth-set VCF (variants shorter than
50 bp, multi-allelic sites split) with `bcftools consensus`, simulates 2x150 bp pairs with
ART_Illumina 2.5.8 (HiSeq X TruSeq profile, fragments 450 +- 50 bp, 2.5x per haplotype copy, a
fixed seed per haplotype and contig), and maps every read back to CHM13 through the consensus chain
files (`art_pe_convert.py`). The pairs are shuffled in a fixed order.

```bash
samtools faidx "$REF"         # once, if genome.fna.fai does not exist
"$E/simulation/simulate_art_pe.sh" -r "$REF" -v "$T.vcf.gz" -m "$MAP" -o art_out -j 6
```

`-j` is the number of ART jobs run at once. The final shuffle uses up to 16 GB of RAM and
temporary space in `art_out/tmp`, which is removed at the end.

Output in `art_out/`: `hg002_art_2x150_5x_R1.fq.gz` and `_R2.fq.gz` (50,148,391 pairs),
`_truth.sam.gz` (the true CHM13 alignment of every read, in the same order) and
`hg002_art_2x150_5x.md5`. The compressed bytes depend on the pigz and zlib versions, so compare the
decompressed contents with the paper's files:

```bash
for f in R1.fq R2.fq truth.sam; do echo "$(zcat art_out/hg002_art_2x150_5x_$f.gz | md5sum | cut -c1-32)  $f"; done
# 6cfd10e4e42657ad404733fd5914e725  R1.fq
# c326d3ad8f6d7c67bd0521b1ace456f0  R2.fq
# 28be3b9161955896a6933097f84bb03f  truth.sam
```

The paper's `.gz` files themselves have the checksums `38c0318211fb71093eeaa046ec601a19` (R1),
`1bfd1e45e36e91548b1bc129b3e0c5a4` (R2) and `7d6bac75958d7864ef11bc35f7cc149f` (truth), written with
pigz 2.8.

Each read name carries its truth:

```
<hap>-<n>:<contig>:<pos1>-<end1><strand1>:<pos2>-<end2><strand2>:<nm1>,<nm2>:<clip1>,<clip2>
```

with the 1-based span of the aligned bases of each mate on CHM13, the true edit distance (NM) and
the leading soft clip of each mate.

`art_pe_validate.py` re-checks the reads of one haplotype and contig against both sequences
(haplotype walk, CHM13 walk, name and mate fields, depth). The per-job directories are kept in
`art_out/jobs/`; the sequences are extracted again for the check:

```bash
samtools faidx art_out/prep/h1.fa NC_060945.1 > h1_chr21.fa
samtools faidx "$REF" NC_060945.1 > chm13_chr21.fa
python3 "$E/simulation/art_pe_validate.py" chm13_chr21.fa art_out/jobs/h1_NC_060945.1:h1_chr21.fa
```

## Read placement

Align the simulated reads with the configuration to test and score the output, for example
RosaSeed (binary and indexes as in the main README):

```bash
bin/bwa-mem3-rosaseed mem -t 24 -k 19 --rs-index idx/2step/ --rs-cap 2000 idx/bm3/genome \
    art_out/hg002_art_2x150_5x_R1.fq.gz art_out/hg002_art_2x150_5x_R2.fq.gz \
  | python3 "$E/placement/evaluate_pe.py" - --expected-pairs 50148391 --label rosaseed --tsv rosaseed.tsv
```

A primary alignment is correct when it is on the true contig and strand and its unclipped start
is within 50 bp (standard) or 5 bp (strict) of the true unclipped start. The script reports
precision, recall and F1 at both tolerances, the same by raw alignment start, structural and
sequence-consistent accuracy, the outcome of each pair, and the number of wrong placements at each
MAPQ cut-off. Reads missing from the output count as unmapped. `--pairs-out` writes one outcome
code per pair for paired tests between aligners.

## Variant calling

DeepVariant and hap.py use chr-named contigs (chr1 ... chrX, chrY), so the reference and each BAM
are renamed first. Each aligner run gets a short `NAME` (for example `rosaseed`, `bwa-mem2`); the
name is used in the file names and is how `bootstrap_f1.py` identifies the aligner.

Once:

```bash
"$E/variant_calling/make_chr_reference.sh" "$REF" "$MAP" genome_chrnames.fna
"$E/variant_calling/make_gene_beds.sh" "$GFF" "$MAP" regions/
```

These write `genome_chrnames.fna` (with its `.fai`) and `regions/genes.sorted.bed` and
`regions/cds.bed` (protein-coding genes and their coding sequence).

Per aligner, here for `NAME=rosaseed` on the HG002 reads:

```bash
NAME=rosaseed
RG='@RG\tID:HG002\tSM:HG002\tPL:ILLUMINA\tLB:HG002_L001\tPU:L001'
bin/bwa-mem3-rosaseed mem -t 24 -k 19 --rs-index idx/2step/ --rs-cap 2000 -R "$RG" idx/bm3/genome \
    <(zcat reads/D1_S1_L001_R1_0*.fastq.gz) <(zcat reads/D1_S1_L001_R2_0*.fastq.gz) \
  | "$E/variant_calling/sam_to_chr_bam.sh" - "$MAP" $NAME.chr.bam 8

"$E/variant_calling/run_deepvariant.sh" genome_chrnames.fna $NAME.chr.bam dv_$NAME 12

micromamba activate happy
for R in wg genes cds; do
  case $R in wg) BED= ;; genes) BED=regions/genes.sorted.bed ;; cds) BED=regions/cds.bed ;; esac
  "$E/variant_calling/run_happy.sh" "$T.vcf.gz" "$T.benchmark.bed" genome_chrnames.fna \
      dv_$NAME/$NAME.vcf.gz happy/$R/$NAME/$NAME $BED
done
micromamba deactivate
```

- `sam_to_chr_bam.sh` sorts and indexes the BAM with 8 threads.
- `run_deepvariant.sh` runs DeepVariant with 12 shards (as in the paper; the default is 24) and
  writes `dv_NAME/NAME.vcf.gz` and `.g.vcf.gz`. On a whole human genome it runs for several hours.
  Docker runs as root, so these files belong to root; `sudo chown -R $USER dv_$NAME` if needed.
- `run_happy.sh` writes hap.py's output under `happy/<region>/NAME/` (`NAME.summary.csv` has the
  F1 scores). Without a regions BED it evaluates the whole benchmark region.

F1 differences against a reference aligner, once every aligner has been through hap.py:

```bash
python3 "$E/variant_calling/bootstrap_f1.py" --ref bwa-mem2 --reps 1000 --block 1000000 --seed 20261017 \
    --region 'wg=happy/wg/*/*.vcf.gz' --region 'genes=happy/genes/*/*.vcf.gz' --region 'cds=happy/cds/*/*.vcf.gz' \
    bootstrap_out/
```

`bootstrap_f1.py` counts hap.py's per-variant decisions in 1 Mb genome blocks, checks the totals
against hap.py's `summary.csv`, resamples the blocks (the same blocks for every aligner in a
replicate) and reports each aligner's F1 minus the reference aligner's with 95% and 90% percentile
intervals. `--ref` must be the `NAME` of one of the runs; if it is missing, the region is skipped
and noted in `bootstrap_out/checks.txt`.
