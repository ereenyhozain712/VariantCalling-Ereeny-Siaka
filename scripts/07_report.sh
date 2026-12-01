#!/bin/bash
# =============================================================================
#  07_report.sh  -  one QC report for the whole run + a short summary
#
#  MultiQC scans results/ and gathers FastQC (raw + trimmed), cutadapt,
#  samtools, BAM post-processing, bcftools and SnpEff into ONE html page.
#  SUMMARY.txt lists the key numbers of the run and where the results are.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need multiqc
RESULTS="$(dirname "$DEMUX_DIR")"

msg "MultiQC ..."
multiqc -f -o "$QC_DIR/multiqc" "$RESULTS" > "$LOG_DIR/07_multiqc.log" 2>&1 \
    || msg "WARNING: MultiQC failed (see $LOG_DIR/07_multiqc.log); the results are still valid"

{
  echo "Pipeline summary - $(date '+%F %T')"
  echo
  echo "Reads assigned to samples : $(awk -F'\t' 'NR>1 && $1!~/unknown/{s+=$2} END{print s}' "$DEMUX_DIR/reads_per_sample.tsv")"
  echo "Unknown reads             : $(awk -F'\t' '$1~/unknown/{print $2}' "$DEMUX_DIR/reads_per_sample.tsv")"
  echo "Reads kept after trimming : $(awk -F'\t' 'NR>1{s+=$3} END{print s}' "$TRIM_DIR/trim_summary.tsv")"
  echo "Mapping rate (all samples): $(awk -F'\t' 'NR>1{t+=$2; m+=$3} END{printf "%.2f %%", (t>0)?100*m/t:0}' "$BAM_DIR/mapping_summary.tsv")"
  echo
  cat "$VCF_DIR/filter_funnel.txt"
  if [ -s "$ANN_DIR/impact_count.tsv" ]; then
      echo; echo "SnpEff impact of the filtered SNPs:"; cat "$ANN_DIR/impact_count.tsv"
  fi
  echo
  echo "Main results:"
  echo "  $VCF_DIR/raw_variants.vcf.gz"
  echo "  $VCF_DIR/filtered_snps.vcf.gz"
  echo "  $VCF_DIR/filtered_snps_genotypes.tsv"
  if [ -s "$ANN_DIR/annotated_snps.vcf.gz" ]; then echo "  $ANN_DIR/annotated_snps.vcf.gz"; fi
  echo "  $QC_DIR/multiqc/multiqc_report.html"
  echo "  $LOG_DIR/main.log"
} > "$RESULTS/SUMMARY.txt"

msg "Done. Report: $QC_DIR/multiqc/multiqc_report.html"
cat "$RESULTS/SUMMARY.txt"
