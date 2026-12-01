# example_output/ — results of the pipeline on the test dataset

These files were produced by running the pipeline on the test dataset in `data/`
(`FC20150701_1.fq.gz`, 48 soybean lines, GBS ApeKI, Ion Torrent):

```bash
bash main.sh
```

They are a copy of the most important files of `results/` (which is not stored in Git),
so the results can be checked without running the pipeline. Running `bash main.sh`
recreates all of them in `results/`.

## Example input → output

| Input (in `data/`) | Output (here) |
|---|---|
| `FC20150701_1.fq.gz` – 250,000 raw reads, all samples pooled | `vcf/filtered_snps.vcf.gz` – 159 SNPs genotyped in 48 samples |
| `FC20150701_1_barcodes.txt` – 48 barcodes | one column per sample (BC09 … BC64) in the VCF |

## Files

| File | Content |
|---|---|
| `SUMMARY.txt` | Key numbers of the run: reads, mapping rate, filter funnel, annotation |
| **`vcf/raw_variants.vcf.gz`** | All variants called (SNPs + indels) before filtering: 5,623 variants (4,653 SNPs, 969 indels), Ts/Tv 1.69 |
| **`vcf/filtered_snps.vcf.gz`** | **Final result**: 159 bi-allelic SNPs after filtering (QUAL ≥ 30, DP ≥ 10, missing ≤ 0.8), Ts/Tv 2.00 |
| `vcf/filter_funnel.txt` | Number of variants left after each filter |
| `vcf/filtered_snps_genotypes.tsv` | Genotype table: one row per SNP, one column per sample (`0/0`, `0/1`, `1/1`, `./.`) |
| `vcf/filtered_snps_per_sample.tsv` | Per sample: homozygous, heterozygous, missing genotypes (%) |
| **`annotation/annotated_snps.vcf.gz`** | The 159 SNPs with SnpEff annotation (INFO field `ANN`: effect, impact, gene) – bonus |
| `annotation/snpeff_summary.html` | SnpEff report (open in a web browser) |
| `annotation/impact_count.tsv`, `effects_count.tsv` | Number of SNPs per impact (HIGH/MODERATE/LOW/MODIFIER) and per effect |
| `qc/multiqc_report.html` | One QC report for every step: FastQC, cutadapt, samtools, BAM post-processing, bcftools, SnpEff (open in a web browser) |
| `qc/reads_per_sample.tsv` | Reads per sample after demultiplexing (step 2) |
| `qc/trim_summary.tsv` | Reads in / kept per sample after cutadapt (step 3) |
| `qc/mapping_summary.tsv` | Mapping rate per sample (step 5) |
| `qc/postprocessing_summary_mqc.tsv` | Alignments before / after BAM cleaning (step 6) |
| **`logs/main.log`** | Complete log of the run: every step, its duration, key numbers, warnings |

## How to read a VCF

```bash
bcftools view -h vcf/filtered_snps.vcf.gz | tail -1        # column names (48 samples)
bcftools view -H vcf/filtered_snps.vcf.gz | head -3        # first SNPs
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' vcf/filtered_snps.vcf.gz | head
```
Columns: `CHROM POS ID REF ALT QUAL FILTER INFO FORMAT` + one column per sample.
`GT` = genotype (`0/0` reference, `1/1` alternative, `0/1` heterozygous, `./.` missing),
`AD` = reads supporting REF,ALT, `DP` = depth.
