# Pipeline wiki — step-by-step documentation and troubleshooting

For each step of `bash main.sh`: **what it does and why**, the **commands**, the **outputs**, **how to check it worked**, and the **errors / warnings** with their solutions. Paths are relative to the repository root. All parameters are in `scripts/config.sh`.

## How main.sh works

```
main.sh
 ├─ 0  checks (main.sh) + reference  → scripts/00_download_reference.sh
 ├─ 1  FastQC raw reads              → scripts/fastqc.sh raw
 ├─ 2  demultiplexing                → scripts/01_demultiplex.sh
 ├─ 3  Phred conversion + trimming   → scripts/02_trim.sh
 ├─ 4  FastQC trimmed reads          → scripts/fastqc.sh trimmed
 ├─ 5  alignment                     → scripts/03_map.sh
 ├─ 6  BAM post-processing           → scripts/03b_clean_bam.sh
 ├─ 7  variant calling               → scripts/04_call_variants.sh
 ├─ 8  filtering                     → scripts/05_filter_variants.sh
 ├─ 9  SnpEff annotation (bonus)     → scripts/06_annotate_snpeff.sh
 └─ 10 MultiQC + SUMMARY.txt         → scripts/07_report.sh
```

* `main.sh` only runs the step scripts in order, from inside `scripts/`. Every step script starts with `source config.sh`, so all steps use the same paths and parameters. Each script can also be run alone, e.g. `cd scripts && bash 03b_clean_bam.sh`.
* `set -Eeuo pipefail`: the pipeline **stops at the first error** (also inside a pipe like `bwa | samtools`). The error message gives the step, the log folder and the command to restart: `bash main.sh --from N`.
* Everything shown on screen is also saved, with time stamps, in `results/logs/main.log`. Each tool writes its own log in `results/logs/`.
* `config.sh` computes the project folder from its own location (`PROJ=...`): no absolute `/home/...` paths, so the repository works wherever it is cloned.

---

## Step 0 — Checks (main.sh) and reference genome (scripts/00_download_reference.sh)

**What and why.** Check everything before starting, so the run does not fail after 10 minutes.
1. Software: `fastqc multiqc sabre cutadapt bwa samtools bcftools curl` (`snpEff` is checked in step 9).
2. Input data: `RAW_FASTQ` and `BARCODES` exist; the barcode file has no Windows line endings.
3. Reference: the 7 files `Gmax_275_v2.0.fa .fai .amb .ann .bwt .pac .sa` must be in `refgenome/`. They are too large for Git (GitHub limit: 100 MB per file), so they are attached to the GitHub release **`reference-genome-v1`**. If any file is missing, `00_download_reference.sh` finds the repository address with `git remote` and downloads it:
   ```bash
   curl -fL -o refgenome/Gmax_275_v2.0.fa https://github.com/ereenyhozain712/VariantCalling-Ereeny-Siaka/releases/download/reference-genome-v1/Gmax_275_v2.0.fa
   ```
   Files already present are not downloaded again (only the first run takes time: 2.7 GB).

**Log:** `logs/00_download_reference.log`.

| Message | Cause → solution |
|---|---|
| `Missing software: sabre ...` | `conda activate varcall` (or create it: `conda env create -f environment.yml`) |
| `Raw FASTQ not found` / `Barcode file not found` | Files missing in `data/`, or wrong name in `config.sh` |
| `Barcode file has Windows line endings` | `sed -i 's/\r$//' data/FC20150701_1_barcodes.txt` |
| `Cannot find the GitHub repository (git remote)` | The folder was downloaded as a ZIP, not cloned → use `git clone`, or download the 7 files from the Releases page into `refgenome/` |
| `Download of X failed` | No internet, or private repository → make the repository public, or download by hand |
| `Missing reference file` after download | Interrupted download → delete that file and run again |

---

## Step 1 — FastQC on the raw reads (scripts/fastqc.sh raw)

**What and why.** Look at the raw data before changing it: quality along the reads, length, GC content, adapters, over-represented sequences. This tells us which cleaning is needed in step 3.
```bash
fastqc -t THREADS -o results/qc/fastqc_raw data/FC20150701_1.fq.gz
```
**Output:** `results/qc/fastqc_raw/FC20150701_1_fastqc.html` · **log:** `logs/00_fastqc_raw.log`.

**What you should see (test data):**

| Module | Result | Expected for GBS? |
|---|---|---|
| Basic statistics | 250,000 reads, 8–199 bp, GC 47 %, encoding "Illumina 1.5" | Yes: Phred+64, converted in step 3 |
| Per base sequence quality | Quality drops along the read (WARN) | Yes: typical of Ion Torrent |
| Sequence length distribution | Very variable (WARN) | Yes: Ion Torrent + GBS fragments |
| Per base sequence content | Strong pattern in the first ~20 bases (FAIL) | Yes: barcode + ApeKI site at the start of every read |
| Adapter content | Up to ~41 % of reads (FAIL) | Removed in step 3 |
| Overrepresented sequences | `AGATCGGAAGAGCGGG` (1.8 %) = adapter dimer (FAIL) | Removed in step 3 (too short) |

FastQC PASS/WARN/FAIL flags are made for whole-genome Illumina data; for GBS several FAILs are expected.

---

## Step 2 — Demultiplexing (scripts/01_demultiplex.sh)

**What and why.** All 48 samples are in one file; each read starts with a sample barcode. sabre finds the barcode, **removes it**, and writes the read into the file of that sample. Reads without a known barcode go to `unknown.fq`.
```bash
cd results/01_demux
sabre se -f data/FC20150701_1.fq.gz -b data/FC20150701_1_barcodes.txt -u unknown.fq
```
**Output:** `results/01_demux/FC20150701_1_BCxx.fq` (one per sample), `unknown.fq`, `reads_per_sample.tsv` · **log:** `logs/01_sabre.log`.

**Check:**
* Test data: 108,328 reads assigned (43 %), 141,672 unknown (57 %), 1,047 (BC50) to 4,154 (BC54) reads per sample. 57 % unknown is normal: the sequencing run contained more samples than the 48 in the barcode file.
* After barcode removal, reads should start with `CAGC` or `CTGC` (ApeKI site G^CWGC):
  ```bash
  awk 'NR%4==2{print substr($0,1,4)}' results/01_demux/FC20150701_1_BC09.fq | sort | uniq -c | sort -k1,1nr | head -3
  ```

| Message | Cause → solution |
|---|---|
| `Input FASTQ not found` / `Barcode file not found` | Check `RAW_FASTQ`, `BARCODES` in `config.sh` |
| `sabre failed - see .../01_sabre.log` | Corrupted FASTQ or wrong barcode file format (must be `BARCODE<TAB>file.fq`) |
| A sample with very few reads | It will have many missing genotypes in step 8 (compare with `filtered_snps_per_sample.tsv`) |

---

## Step 3 — Quality conversion and trimming (scripts/02_trim.sh)

**What and why.**
1. **Phred+64 → Phred+33** (when `PHRED_INPUT=64`): each quality character is shifted by −31 (e.g. `Y` Q25 → `:` Q25). Without it, every tool would read `Y` as Q56: no quality trimming, and false confidence in sequencing errors.
2. **cutadapt**:
   * `-a AGATCGGAAGAGC` – the sequencer reads into the adapter when the DNA fragment is shorter than the read; adapter bases are not soybean DNA and would prevent mapping or create false SNPs.
   * `-q 20` – trim the 3′ end while bases have quality < 20 (1 % error).
   * `-m 50` – discard reads < 50 bp: too short to be placed uniquely on a 1-Gb duplicated genome (also removes adapter dimers).
```bash
awk '<Phred+64 to +33 on every 4th line>' BC09.fq | cutadapt -j THREADS -a AGATCGGAAGAGC -q 20 -m 50 -o BC09.trim.fq.gz -
```
**Output:** `results/02_trimmed/<sample>.trim.fq.gz`, `trim_summary.tsv` · **logs:** `logs/02_cutadapt_<sample>.log` (Reads with adapters, Reads that were too short, Quality-trimmed, length table).

**Check (test data):** ~60 % of reads had adapter; 97,200 of 108,328 reads kept (90 %); BC09: 1,735 → 1,539 reads.

| Message | Cause → solution |
|---|---|
| `No demultiplexed files. Run 01_demultiplex.sh first.` | Step 2 failed or was skipped → `bash main.sh --from 2` |
| `cutadapt failed for <sample>` | Read `logs/02_cutadapt_<sample>.log`; often a wrong `PHRED_INPUT` |
| Almost no adapter found | Wrong `ADAPTER` in `config.sh`: check FastQC "Overrepresented sequences" |

---

## Step 4 — FastQC on the trimmed reads (scripts/fastqc.sh trimmed)

**What and why.** Confirm that the cleaning worked.
```bash
fastqc -t THREADS -o results/qc/fastqc_trimmed results/02_trimmed/*.trim.fq.gz
```
**Output:** `results/qc/fastqc_trimmed/` · **log:** `logs/02_fastqc_trimmed.log`.

**Check:** Adapter Content now **PASS**; all reads ≥ 50 bp; encoding "Sanger / Illumina 1.9" (Phred+33). Per base sequence content still FAILs: expected, every read still starts with the ApeKI site.

---

## Step 5 — Alignment (scripts/03_map.sh)

**What and why.** Each read is aligned to the reference genome to find where it comes from and how it differs. BWA-MEM uses the BWA index (`.amb .ann .bwt .pac .sa`).
```bash
bwa mem -t THREADS -R "@RG\tID:BC09\tSM:BC09\tPL:IONTORRENT\tLB:BC09" Gmax_275_v2.0.fa BC09.trim.fq.gz \
  | samtools sort -o BC09.bam -
samtools index BC09.bam ; samtools flagstat BC09.bam ; samtools stats BC09.bam
```
* `-R` read group: writes the sample name (`SM:BC09`) in the BAM; bcftools uses it as the sample column name in the VCF.
* The pipe sends SAM text directly to `samtools sort`: no huge SAM file on disk.

**Output:** `results/03_bam/<sample>.bam` + `.bai`, `.flagstat.txt`, `.stats.txt`, `bamlist.txt`, `mapping_summary.tsv` · **logs:** `logs/03_bwa_<sample>.log`, `logs/03_sort_<sample>.log`.

**Check (test data):** 97.3 % mapped (94.3–98.5 % per sample). ~16 % of reads have MAPQ 0 (they fit equally well at several places: soybean had two whole-genome duplications); they are ignored in step 7 (`MAPQ_MIN=20`).

| Message | Cause → solution |
|---|---|
| `Missing reference file: ...` | Reference incomplete → see step 0 |
| `[E::bwa_idx_load_from_disk] fail to locate the index files` | Truncated `.bwt` / `.sa` → delete them and run again (re-downloaded) |
| `Killed` | Not enough RAM (BWA loads ~5 GB for soybean) → close programs, `THREADS=2` |
| `mapping failed for <sample>` | Read `logs/03_bwa_<sample>.log` |

---

## Step 6 — BAM post-processing (scripts/03b_clean_bam.sh)

**What and why.**
1. **Cleaning** – `samtools view -b -F 0x104` removes unmapped (flag 4) and secondary (flag 256) alignments: they are not used for calling and only take space.
2. **Duplicate removal (optional: `bash main.sh --rmdup`, or `REMOVE_DUPLICATES=1` in `config.sh`)** – `samtools collate | fixmate -m | sort | markdup -r`. PCR duplicates can inflate the support for a variant. **Off by default for GBS**: all reads of a GBS locus start at the same restriction site, so independent reads look like duplicates and removing them would delete most of the data. Use it for whole-genome (random shearing) data.
3. **Re-index** (`samtools index`). The `samtools stats` / `flagstat` files made by `03_map.sh` (before cleaning) are kept, so MultiQC shows the real mapping rate, including unmapped reads.

**Output:** cleaned `results/03_bam/<sample>.bam` + `.bai`, `postprocessing_summary_mqc.tsv` (alignments before / after cleaning, removed, duplicates removed; shown in the MultiQC report as the section **"BAM post-processing (03b_clean_bam.sh)"**) · **log:** `logs/03_markdup_<sample>.log` (only with `--rmdup`).

The cleaning does not change the variant calls (bcftools ignores unmapped and secondary reads anyway), so the expected numbers of steps 7–8 stay the same.

| Message | Cause → solution |
|---|---|
| `failed to create temporary file` | Disk full or no write permission → free space, work in `~` |
| `[markdup] error` | Old samtools → update the environment (`samtools ≥ 1.15`) |

---

## Step 7 — Variant calling (scripts/04_call_variants.sh)

**What and why.** At every covered position, the reads of **all samples together** are compared with the reference (joint calling).
```bash
bcftools mpileup -f Gmax_275_v2.0.fa -b bamlist.txt -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou \
  | bcftools call -mv -Oz -o raw_variants.vcf.gz
bcftools index raw_variants.vcf.gz ; bcftools stats -s - raw_variants.vcf.gz
```
* `mpileup` computes genotype likelihoods; `-q 20` ignores reads with MAPQ < 20 (paralogs), `-Q 20` bases with quality < 20; `-a AD,DP` stores allele depths and depth per sample.
* `call -m` multiallelic caller; `-v` writes only variable sites.

**Output:** `results/04_vcf/raw_variants.vcf.gz` + index, `raw_variants.stats.txt` · **logs:** `logs/04_mpileup.log`, `logs/04_call.log`.

**Reading the VCF:** `CHROM POS ID REF ALT QUAL FILTER INFO FORMAT` + one column per sample. `GT` genotype (`0/0`, `0/1`, `1/1`, `./.` missing), `PL` genotype likelihoods, `DP` depth, `AD` reads for REF,ALT.

**Check (test data):** 48 samples · 5,623 variants (4,653 SNPs + 970 indels) · Ts/Tv = 1.69. Ts/Tv ≈ 2 for real plant SNPs, ≈ 0.5 for random errors: many raw variants are errors, removed in step 8.

| Message | Cause → solution |
|---|---|
| `No bamlist.txt. Run 03_map.sh first.` | Step 5 failed → `bash main.sh --from 5` |
| `variant calling failed` | Read `logs/04_mpileup.log` and `logs/04_call.log` |
| `sequence ... not found` | BAMs made with another reference → run again from step 5 |

---

## Step 8 — Filtering and genotype table (scripts/05_filter_variants.sh)

**What and why.** Keep only reliable, useful SNPs. Filters are applied one after the other; the number left after each one is written in `filter_funnel.txt`.

| # | Filter | bcftools | Why |
|---|---|---|---|
| 1 | Bi-allelic SNPs | `view -v snps -m2 -M2` | most analyses use simple 2-allele SNPs |
| 2 | QUAL ≥ 30 | `-i 'QUAL>=30'` | ≤ 1/1000 chance the site is not variable |
| 3 | Total depth ≥ 10 | `-i 'INFO/DP>=10'` | enough reads to trust the site |
| 4 | Missing ≤ 0.8 | `-i 'F_MISSING<=0.8'` | site genotyped in enough samples |
| 5 | MAF ≥ 0 | `-i 'MAF>=0'` | off by default; e.g. 0.05 removes rare SNPs |

**Output:** `filtered_snps.vcf.gz`, `filter_funnel.txt`, `filtered_snps_genotypes.tsv`, `filtered_snps_per_sample.tsv`, `filtered_snps.stats.txt`.

**Check (test data):** 5,623 → 4,653 → 743 → 205 → 159 → **159 SNPs** · Ts/Tv rises to 2.00 · mean missing ≈ 52 % · heterozygosity ≈ 1.1 % (soybean is self-pollinating: almost all genotypes should be homozygous) · `MIN_MAF=0.05` → 6 SNPs · `MAX_MISSING=0.5` → 57 SNPs.
* High missing data is normal for low-coverage GBS (each sample covers a different random subset of loci); it is usually filled by imputation.
* Most SNPs are `1/1` in all samples: differences between the reference (Williams 82) and the whole population, not useful for GWAS; a MAF filter removes them.

> **Why are there no indels in the final VCF?**
> Filter 1 (`bcftools view -v snps -m2 -M2`) keeps only bi-allelic SNPs, so the 969 indels of the raw VCF are removed **on purpose**:
> * Ion Torrent reads contain many **false indels** in homopolymers (runs of the same base, e.g. `AAAAAA`), so indel calls from this data are unreliable.
> * Most genetic analyses (GWAS, genetic maps, diversity) use simple 2-allele SNPs.
>
> The indels are still available in `results/04_vcf/raw_variants.vcf.gz`. The method itself (short reads + `bcftools call`) finds only SNPs and small indels; large structural variants (big deletions, duplications, inversions) cannot be detected with GBS data.

| Message | Cause → solution |
|---|---|
| `No SNP left after filtering - relax the filters` | Lower `MIN_DP` / `MIN_QUAL` or raise `MAX_MISSING` in `config.sh`, then `bash main.sh --from 8` |
| `No ... raw_variants.vcf.gz. Run 04_call_variants.sh first.` | Step 7 failed → `bash main.sh --from 7` |

---

## Step 9 — Functional annotation with SnpEff (scripts/06_annotate_snpeff.sh, bonus)

**What and why.** SnpEff predicts the effect of each SNP on the genes (intergenic, upstream, intron, synonymous, missense, stop gained…) and its impact (HIGH / MODERATE / LOW / MODIFIER). This turns a list of positions into biological information, e.g. which SNPs change a protein, or which genes are near a GWAS signal.

**Which variants are annotated?** Only the final filtered SNPs of step 8 (`filtered_snps.vcf.gz`, 159 SNPs with the test data). Indels are not annotated: they were removed in step 8 because indel calls from Ion Torrent reads are unreliable (see step 8). Annotating the raw, unfiltered indels would mostly annotate sequencing errors and could wrongly suggest broken genes (e.g. false `frameshift_variant`, HIGH impact). To annotate indels, they would first need to be filtered like the SNPs (QUAL, depth, missing data).

**How.** The step runs **automatically** when a gene annotation (GFF3) is in `annotation/`. The repository contains the soybean annotation from Ensembl Plants (`Glycine_max_v2.1`, the same assembly as our FASTA, Wm82.a2.v1).
1. A SnpEff database is built from the reference FASTA + the GFF3 (only the first time; reused afterwards):
   ```bash
   # results/05_annotation/snpeff_data/custom_Gmax_275_v2.0/  sequences.fa (link) + genes.gff
   snpEff build -c snpEff.config -gff3 -noCheckCds -noCheckProtein custom_Gmax_275_v2.0
   ```
   Ensembl names the chromosomes `1, 2 … 20`, our FASTA `Chr01 … Chr20`: the script renames them in the GFF (`1 → Chr01`) before the build, otherwise SnpEff would find no gene on our chromosomes. The number of GFF features on reference sequences is written in the log.
2. The filtered SNPs of step 8 are annotated:
   ```bash
   bcftools view filtered_snps.vcf.gz | snpEff ann -stats snpeff_summary.html -csvStats snpeff_summary.csv custom_Gmax_275_v2.0 \
     | bcftools view -Oz -o annotated_snps.vcf.gz
   ```
To use another annotation, put its GFF3 in `annotation/` (or set `GFF=` in `config.sh`).

**Output:** `results/05_annotation/annotated_snps.vcf.gz` (INFO field `ANN=allele|effect|impact|gene|...`), `snpeff_summary.html`, `snpeff_summary.csv` (read by MultiQC), `effects_count.tsv`, `impact_count.tsv` · **logs:** `logs/06_snpeff_build.log`, `logs/06_snpeff.log`.

**Check:**
```bash
bcftools query -f '%CHROM\t%POS\t%INFO/ANN\n' results/05_annotation/annotated_snps.vcf.gz | cut -d'|' -f1-4 | head
cat results/05_annotation/impact_count.tsv
```
With GBS, most SNPs are intergenic or near genes (MODIFIER); a few are in coding sequences (LOW = synonymous, MODERATE = missense).

**This step is a bonus:** if it cannot run, the script writes a **WARNING** and the pipeline still finishes; the VCF of step 8 is not affected.

| Message | Cause → solution |
|---|---|
| `No gene annotation in annotation/ ...: annotation skipped` | The GFF3 is missing from `annotation/` |
| `snpEff not installed` | `conda env update -f environment.yml` |
| `GFF chromosome names do not match the reference` | GFF of another assembly → use a GFF of Wm82.a2.v1 / Glycine_max_v2.1 |
| `SnpEff database build failed` / `OutOfMemoryError` in `06_snpeff_build.log` | Not enough memory → change `SNPEFF_MEM` in `scripts/config.sh` (e.g. `4g` or `8g`), then `bash main.sh --from 9` |
| Many `WARNING_..._CHROMOSOME` in `06_snpeff.log` | SNPs on unplaced scaffolds whose names differ between Ensembl and Phytozome: those SNPs are not annotated; chromosomes are |

---

## Step 10 — MultiQC report and summary (scripts/07_report.sh)

**What and why.** Gather all QC results (FastQC raw + trimmed, cutadapt, samtools, BAM post-processing, bcftools, SnpEff) in one HTML page to spot outlier samples, and write the key numbers in `SUMMARY.txt`.
```bash
multiqc -f -o results/qc/multiqc results/
```
**Output:** `results/qc/multiqc/multiqc_report.html`, `results/SUMMARY.txt` · **log:** `logs/07_multiqc.log`. If MultiQC fails, only a WARNING is written: the results are still valid.

---

## After the run: where to check the results

| What | Where | How |
|---|---|---|
| Key numbers of the run | `results/SUMMARY.txt` | `cat results/SUMMARY.txt` |
| Final SNPs (VCF) | `results/04_vcf/filtered_snps.vcf.gz` | `bcftools view -H results/04_vcf/filtered_snps.vcf.gz \| head` |
| Genotype table | `results/04_vcf/filtered_snps_genotypes.tsv` | open in Excel, or `column -t ... \| less -S` |
| Annotated SNPs (bonus) | `results/05_annotation/annotated_snps.vcf.gz` | `bcftools query -f '%CHROM\t%POS\t%INFO/ANN\n' ... \| cut -d'\|' -f1-4 \| head` |
| QC of every step | `results/qc/multiqc/multiqc_report.html` | WSL: `explorer.exe "$(wslpath -w FILE)"` · macOS: `open FILE` · Linux: `xdg-open FILE` |
| SnpEff report | `results/05_annotation/snpeff_summary.html` | same as above |
| Log of the run | `results/logs/main.log` | `less results/logs/main.log` |

More commands and what to look at: README.md, section *"After the run: check the results"*.

---

## General errors

| Message | Cause → solution |
|---|---|
| `ERROR: pipeline stopped at step N ...` | Read the log of that step in `results/logs/`, fix, then `bash main.sh --from N` |
| `$'\r': command not found` | File edited on Windows → `sed -i 's/\r$//' main.sh scripts/*.sh` |
| `Permission denied` | Run with `bash main.sh` |
| Very slow, path errors | Working in `/mnt/c/...` or OneDrive, or a path with spaces → clone into `~` |
| `explorer.exe: command not found` | Not on WSL → open HTML reports with `open` (macOS) or `xdg-open` (Linux) |
