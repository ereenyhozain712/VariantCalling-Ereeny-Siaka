# BVG-7003 · Assignment 2 — Automated variant-calling pipeline (FASTQ → VCF)

**Group members:** _Ereeny Hozain · Siaka Yonawa Kone ·_

One command, `bash main.sh`, takes the raw sequencing reads in `data/` and produces a filtered VCF of SNPs (plus a genotype table, QC reports and logs), with no manual intervention. `main.sh` is short: it runs the step scripts of `scripts/` in order (one small script per step), stops at the first error and writes a log. All paths and parameters are in `scripts/config.sh`.

---

## Quick start

```bash
git clone https://github.com/ereenyhozain712/VariantCalling-Ereeny-Siaka.git
cd VariantCalling-Ereeny-Siaka
conda env create -f environment.yml || conda env update -f environment.yml
conda activate varcall
bash main.sh
```

The `conda` line creates the environment `varcall` with all the software, or, if a `varcall` environment already exists (e.g. from the W11 exercise), **updates** it with the tools it is missing (SnpEff).

On the first run, step 0 downloads the reference genome and its BWA index (7 files, 2.7 GB) from this repository's GitHub release **`reference-genome-v1`** into `refgenome/` (the files are too large for Git), then runs every step, including the SnpEff annotation (bonus). Main results: `results/04_vcf/filtered_snps.vcf.gz` and `results/05_annotation/annotated_snps.vcf.gz`; short summary: `results/SUMMARY.txt`.

**Example input / output:** the test dataset is in [`data/`](data/); the results of our own run on it (VCF files, annotation, MultiQC report, log) are in [`example_output/`](example_output/), so they can be checked without running anything.

## After the run: check the results

When the last line on screen is **`Pipeline finished successfully`**, everything is in `results/`. From the repository folder:

**1. Summary of the whole run** (reads, mapping rate, filter funnel, SnpEff impacts, list of result files)
```bash
cat results/SUMMARY.txt
```

**2. The VCF files** (main result)
```bash
V=results/04_vcf/filtered_snps.vcf.gz
bcftools view -H $V | wc -l                                  # number of final SNPs (159 with the test data)
bcftools query -l $V | tr '\n' ' '; echo                     # the 48 sample names
bcftools view -H $V | head -30 | cut -f1-10                   # first SNPs: 9 fixed columns + first sample
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' $V | head -30 | cut -f1-10   # genotypes (0/0, 1/1, 0/1, ./.)
cat results/04_vcf/filter_funnel.txt                         # variants left after each filter
```
The same genotypes as a table (opens in Excel): `results/04_vcf/filtered_snps_genotypes.tsv`.
All variants before filtering (SNPs + indels): `results/04_vcf/raw_variants.vcf.gz`.

Annotated SNPs (SnpEff, bonus): effect, impact and gene of each SNP
```bash
bcftools query -f '%CHROM\t%POS\t%INFO/ANN\n' results/05_annotation/annotated_snps.vcf.gz | cut -d'|' -f1-4 | head
cat results/05_annotation/impact_count.tsv
```

**3. The MultiQC report** (quality control of every step in one page) and the SnpEff report — open them in a web browser:

| System | MultiQC | SnpEff |
|---|---|---|
| Windows (WSL) | `explorer.exe "$(wslpath -w results/qc/multiqc/multiqc_report.html)"` | `explorer.exe "$(wslpath -w results/05_annotation/snpeff_summary.html)"` |
| macOS | `open results/qc/multiqc/multiqc_report.html` | `open results/05_annotation/snpeff_summary.html` |
| Linux | `xdg-open results/qc/multiqc/multiqc_report.html` | `xdg-open results/05_annotation/snpeff_summary.html` |

In MultiQC: *General Statistics* (one row per sample), *FastQC* (raw vs trimmed reads: adapters removed), *Cutadapt* (reads kept), *Samtools* (≈ 97 % mapped), *BAM post-processing* (cleaning), *Bcftools* (raw variants vs filtered SNPs, Ts/Tv 1.69 → 2.00), *SnpEff* (effects of the SNPs).

If something went wrong, the full log of the run is `results/logs/main.log` (see §6).

---

## 1. Purpose and functionality

| Step | What | Tool(s) | Done by |
|---|---|---|---|
| 0 | Checks software and input data (`main.sh`); downloads the reference from the GitHub release if missing | curl | `scripts/00_download_reference.sh` |
| 1 | Quality control of the raw reads | FastQC | `scripts/fastqc.sh raw` |
| 2 | Demultiplexing: one pooled FASTQ → one FASTQ per sample (barcode removed) | sabre | `scripts/01_demultiplex.sh` |
| 3 | Phred+64 → Phred+33 conversion, adapter removal, 3′ quality trimming, length filter | awk, cutadapt | `scripts/02_trim.sh` |
| 4 | Quality control of the trimmed reads | FastQC | `scripts/fastqc.sh trimmed` |
| 5 | Alignment to the reference with read groups; sorting; indexing; mapping statistics | bwa mem, samtools | `scripts/03_map.sh` |
| 6 | BAM post-processing: remove unmapped/secondary alignments, optional duplicate removal, re-index | samtools | `scripts/03b_clean_bam.sh` |
| 7 | Joint variant calling (SNPs + indels) on all samples | bcftools mpileup + call | `scripts/04_call_variants.sh` |
| 8 | Filtering (bi-allelic SNPs, QUAL, depth, missing data, MAF), genotype table, per-sample QC | bcftools | `scripts/05_filter_variants.sh` |
| 9 | Functional annotation **(bonus)**: effect of each SNP on genes (missense, synonymous, intron, …) and its impact | SnpEff | `scripts/06_annotate_snpeff.sh` |
| 10 | One combined QC report + run summary | MultiQC | `scripts/07_report.sh` |

Every step is described in detail, with its possible errors, in **[WIKI](https://github.com/ereenyhozain712/VariantCalling-Ereeny-Siaka/wiki)**.

---

## 2. Repository structure

```
.
├── main.sh                       # THE pipeline: runs all steps in order (bash main.sh)
├── scripts/
│   ├── config.sh                 # all paths and parameters (the only file to edit)
│   ├── 00_download_reference.sh  # step 0  - reference genome from the GitHub release
│   ├── fastqc.sh                 # steps 1 and 4 - FastQC (raw / trimmed reads)
│   ├── 01_demultiplex.sh         # step 2  - sabre
│   ├── 02_trim.sh                # step 3  - Phred conversion + cutadapt
│   ├── 03_map.sh                 # step 5  - bwa mem + samtools sort/index/stats
│   ├── 03b_clean_bam.sh          # step 6  - BAM cleaning (+ optional duplicate removal)
│   ├── 04_call_variants.sh       # step 7  - bcftools mpileup | call
│   ├── 05_filter_variants.sh     # step 8  - bcftools filters + tables
│   ├── 06_annotate_snpeff.sh     # step 9  - SnpEff annotation (bonus)
│   └── 07_report.sh              # step 10 - MultiQC + SUMMARY.txt
├── data/
│   ├── FC20150701_1.fq.gz            # test dataset: raw reads
│   └── FC20150701_1_barcodes.txt     # test dataset: barcodes
├── annotation/
│   └── Glycine_max.Glycine_max_v2.1.<release>.gff3.gz   # soybean genes (Ensembl Plants), for SnpEff
├── example_output/                # results of our run on the test dataset (copied from results/)
│   ├── README.md                 # explains each file
│   ├── SUMMARY.txt               # key numbers of the run
│   ├── vcf/                      # THE VCF FILES (required deliverable)
│   │   ├── raw_variants.vcf.gz           # all variants before filtering (SNPs + indels)
│   │   ├── filtered_snps.vcf.gz          # FINAL RESULT: filtered bi-allelic SNPs
│   │   ├── filter_funnel.txt             # variants left after each filter
│   │   ├── filtered_snps_genotypes.tsv   # genotype table (1 row per SNP, 1 column per sample)
│   │   └── filtered_snps_per_sample.tsv  # missing data and heterozygosity per sample
│   ├── annotation/               # bonus: SnpEff
│   │   ├── annotated_snps.vcf.gz         # filtered SNPs with effect, impact and gene
│   │   ├── snpeff_summary.html           # SnpEff report
│   │   ├── impact_count.tsv              # SNPs per impact (HIGH/MODERATE/LOW/MODIFIER)
│   │   └── effects_count.tsv             # SNPs per effect (missense, synonymous, ...)
│   ├── qc/                       # reports and per-step summaries
│   │   ├── multiqc_report.html           # QC of every step in one page
│   │   ├── reads_per_sample.tsv          # step 2 - reads per sample after demultiplexing
│   │   ├── trim_summary.tsv              # step 3 - reads kept after trimming
│   │   ├── mapping_summary.tsv           # step 5 - % mapped per sample
│   │   └── postprocessing_summary_mqc.tsv  # step 6 - alignments before / after cleaning
│   └── logs/
│       └── main.log              # the log file of the run (required deliverable)
├── refgenome/                  # filled automatically from the release "reference-genome-v1"
├── environment.yml             # conda environment (all software)
├── README.md                   # this file
```

`results/` is created by the pipeline. Paths are never written as `/home/...`: `config.sh` finds the project folder from its own location, so the repository works wherever it is cloned.

---

## 3. Input and output files

### Inputs

| File | Format |
|---|---|
| `data/FC20150701_1.fq.gz` | FASTQ (gzip), single-end. 4 lines per read: `@name`, sequence, `+`, qualities. Test data: 250,000 Ion Torrent reads of 48 soybean lines, GBS with ApeKI, Phred+64 quality encoding. Each read starts with a sample barcode. |
| `data/FC20150701_1_barcodes.txt` | Text, one sample per line: `BARCODE<TAB>output_file.fq` (sabre format). 48 samples (BC09 … BC64). |
| `refgenome/Gmax_275_v2.0.fa` + `.fai .amb .ann .bwt .pac .sa` | Reference FASTA (soybean Williams 82, Wm82.a2.v1) + samtools index + BWA index. Downloaded automatically from the release `reference-genome-v1`. |
| `annotation/*.gff3.gz` | Gene annotation (GFF3) of the same assembly (Ensembl Plants Glycine_max_v2.1 = Wm82.a2.v1), used by SnpEff. Ensembl names chromosomes `1…20`; `06_annotate_snpeff.sh` converts them to `Chr01…Chr20` automatically. |

**If you want to try another dataset:** put the files in `data/` and change `RAW_FASTQ`, `BARCODES`, `REF`, `PHRED_INPUT` (33 for modern data), `ADAPTER` and `PLATFORM` in `scripts/config.sh`.

### Outputs (`results/`)

| File | Content |
|---|---|
| `04_vcf/raw_variants.vcf.gz` | All variant sites (SNPs + indels), one column per sample. FORMAT: `GT`, `PL`, `DP`, `AD`. |
| `04_vcf/filtered_snps.vcf.gz` | **Final filtered SNPs (main result).** Bi-allelic SNPs only: indels are removed on purpose in step 8 (Ion Torrent produces many false indels in homopolymers); they remain in `raw_variants.vcf.gz`. |
| `04_vcf/filtered_snps_genotypes.tsv` | Table: `CHROM POS REF ALT QUAL` + one column per sample (`0/0`, `0/1`, `1/1`, `./.`). |
| `04_vcf/filtered_snps_per_sample.tsv` | Per sample: hom-ref, hom-alt, het, missing, % missing, % het. |
| `04_vcf/filter_funnel.txt` | Number of variants left after each filter. |
| `04_vcf/*.stats.txt` | `bcftools stats` (Ts/Tv, SNP/indel counts, per sample). |
| `01_demux/reads_per_sample.tsv` | Reads per sample after demultiplexing (+ unknown). |
| `02_trimmed/trim_summary.tsv` | Reads in / kept per sample after cutadapt. |
| `03_bam/*.bam` (+ `.bai`) | Sorted, cleaned, indexed alignments. |
| `03_bam/mapping_summary.tsv`, `postprocessing_summary_mqc.tsv` (also shown in MultiQC), `*.flagstat.txt`, `*.stats.txt` | Mapping and post-processing statistics. |
| `05_annotation/annotated_snps.vcf.gz` | **Filtered SNPs with SnpEff annotation** (INFO field `ANN`: effect, impact, gene). |
| `05_annotation/snpeff_summary.html`, `effects_count.tsv`, `impact_count.tsv` | SnpEff report; number of SNPs per effect and per impact. |
| `qc/fastqc_raw/`, `qc/fastqc_trimmed/` | FastQC reports. |
| `qc/multiqc/multiqc_report.html` | One page with all QC (FastQC, cutadapt, samtools, bcftools, SnpEff). |
| `logs/main.log` | **Main log** of the run (see §6). |
| `SUMMARY.txt` | Key numbers of the run and list of main results. |

---

## 4. Dependencies and installation

Software: FastQC, MultiQC, sabre, cutadapt, BWA, SAMtools, BCFtools, curl, and optionally SnpEff. All are installed by conda from `environment.yml`.

```bash
# conda (Miniforge), if not installed yet
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh
bash Miniforge3-$(uname)-$(uname -m).sh -b
~/miniforge3/bin/conda init bash && exec bash

# environment: create it, or update it if "varcall" already exists (e.g. from W11)
conda env create -f environment.yml || conda env update -f environment.yml
conda activate varcall          # every time you open a new terminal
snpEff -version                 # check: all tools installed, including SnpEff
```

Mac with Apple silicon: if the environment fails, use `CONDA_SUBDIR=osx-64 conda env create -f environment.yml`.
Windows: use WSL (Ubuntu) and clone the repository in your Linux home (`~`), not in `/mnt/c/...` or OneDrive.

---

## 5. How to run the pipeline

```bash
bash main.sh                       # whole pipeline (steps 0 to 10)
bash main.sh --from 7              # restart from step 7 (after fixing an error)
bash main.sh --rmdup               # also remove PCR duplicates in step 6 (not advised for GBS)
bash main.sh --from 9               # redo only the annotation and the report
bash main.sh --help
```

### Parameters (in `scripts/config.sh`)

| Parameter | Value | Meaning |
|---|---|---|
| `THREADS` | 4 | CPU threads |
| `PHRED_INPUT` | 64 | Quality encoding of the raw reads (test data = Phred+64, converted to Phred+33) |
| `ADAPTER` | `AGATCGGAAGAGC` | 3′ adapter removed by cutadapt (`-a`) |
| `QUAL_TRIM` | 20 | cutadapt `-q`: trim 3′ bases with quality < 20 |
| `MIN_LEN` | 50 | cutadapt `-m`: discard reads < 50 bp after trimming |
| `PLATFORM` | `IONTORRENT` | Platform in the BAM read group |
| `MAPQ_MIN` | 20 | `mpileup -q`: ignore reads with mapping quality < 20 |
| `BASEQ_MIN` | 20 | `mpileup -Q`: ignore bases with quality < 20 |
| `MIN_QUAL` | 30 | Keep sites with QUAL ≥ 30 |
| `MIN_DP` | 10 | Keep sites with total depth ≥ 10 |
| `MAX_MISSING` | 0.8 | Keep sites with ≤ 80 % missing genotypes |
| `MIN_MAF` | 0 | Minor-allele frequency filter (0 = off) |
| `REF_RELEASE_TAG` | `reference-genome-v1` | GitHub release holding the 7 reference files (step 0) |
| `CLEAN_FLAGS` | `0x104` | `samtools view -F`: alignments removed in step 6 (unmapped + secondary) |
| `REMOVE_DUPLICATES` | 0 | 1 = remove PCR duplicates in step 6 (same as `bash main.sh --rmdup`); keep 0 for GBS |
| `GFF` | first `annotation/*.gff3.gz` | Gene annotation used by SnpEff (step 9) |
| `SNPEFF_MEM` | `6g` | Java memory for SnpEff (use `4g` on a small laptop) |

### Expected results with the test dataset

| Step | Result |
|---|---|
| Demultiplexing | 108,328 reads assigned (43 %), 141,672 unknown; 1,047 (BC50) to 4,154 (BC54) reads per sample |
| Trimming | ~60 % of reads with adapter; 97,200 reads kept (90 %) |
| Mapping | 97.3 % mapped (94.3–98.5 % per sample) |
| Variant calling | 5,623 variants: 4,653 SNPs + 970 indels; Ts/Tv = 1.69 |
| Filtering | **159 SNPs**; Ts/Tv = 2.00; mean missing per sample ≈ 52 %; heterozygosity ≈ 1.1 % |

The many missing genotypes are normal for GBS with ~2,000 reads per sample: each sample covers a different subset of the restriction-site loci (see **[WIKI](https://github.com/ereenyhozain712/VariantCalling-Ereeny-Siaka/wiki)**, step 8).

---

## 6. Log files and troubleshooting

* `results/logs/main.log` – the whole run: start and duration of each step, key numbers, every **WARNING** and **ERROR**. If the pipeline stops, the last lines say which step failed and the command to restart from that step (`bash main.sh --from N`).
* One log per tool and per sample in `results/logs/`: `00_download_reference.log`, `00_fastqc_raw.log`, `01_sabre.log`, `02_cutadapt_<sample>.log`, `02_fastqc_trimmed.log`, `03_bwa_<sample>.log`, `03_sort_<sample>.log`, `03_markdup_<sample>.log`, `04_mpileup.log`, `04_call.log`, `06_snpeff.log`, `07_multiqc.log`.

| Message | Cause → solution |
|---|---|
| `Missing software: ... Did you run: conda activate varcall ?` | Environment not active → `conda activate varcall`; still missing → `conda env update -f environment.yml` |
| `WARNING: snpEff not installed` | Old `varcall` environment (W11) → `conda env update -f environment.yml`, then `bash main.sh --from 9` |
| `Download of ... failed` | No internet, or the repository is private → make it public, or download the 7 files from the Releases page into `refgenome/` |
| `Missing reference file: ...` | Incomplete download → delete the incomplete file in `refgenome/` and run again |
| `Killed` during step 5 | Not enough memory → close other programs, set `THREADS=2` in `config.sh` |
| `$'\r': command not found` | A file was edited on Windows → `sed -i 's/\r$//' main.sh scripts/*.sh` |
| `No SNP left after filtering` | Filters too strict → relax them in `config.sh` |
| `WARNING: SnpEff database build failed` | Not enough memory → change `SNPEFF_MEM` in `scripts/config.sh` to fit your RAM, then `bash main.sh --from 9` (the VCF of step 8 is not affected) |
| Very slow / path errors | Working in `/mnt/c/...` or OneDrive → clone into `~` |

All errors and their solutions, step by step: **[WIKI](https://github.com/ereenyhozain712/VariantCalling-Ereeny-Siaka/wiki)**.
