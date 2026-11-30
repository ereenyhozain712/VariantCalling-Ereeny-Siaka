#!/bin/bash
# =============================================================================
#  04_call_variants.sh  -  call SNPs/indels jointly in all samples (bcftools)
#
#  bcftools mpileup : reads all BAMs, computes genotype likelihoods per site
#       -f  reference FASTA        -b  file with the list of BAMs
#       -q  min mapping quality    -Q  min base quality
#       -a  extra per-sample fields: AD (allele depth), DP (depth)
#  bcftools call    : turns likelihoods into genotypes
#       -m  multiallelic caller    -v  output variant sites only
#
#  NOTE: the old "samtools mpileup -g" is deprecated - use bcftools mpileup.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need bcftools

[ -s "$BAM_DIR/bamlist.txt" ] || die "No bamlist.txt. Run 03_map.sh first."
[ -s "$REF.fai" ] || die "Missing $REF.fai"
mkdir -p "$VCF_DIR"
RAW="$VCF_DIR/raw_variants.vcf.gz"

msg "bcftools mpileup | bcftools call  on $(wc -l < "$BAM_DIR/bamlist.txt") BAM files ..."
bcftools mpileup --threads "$THREADS" -f "$REF" -b "$BAM_DIR/bamlist.txt" \
         -q "$MAPQ_MIN" -Q "$BASEQ_MIN" -a FORMAT/AD,FORMAT/DP -Ou \
         2> "$LOG_DIR/04_mpileup.log" \
  | bcftools call --threads "$THREADS" -mv -Oz -o "$RAW" \
         2> "$LOG_DIR/04_call.log" \
  || die "variant calling failed - see $LOG_DIR/04_mpileup.log and 04_call.log"

bcftools index -f "$RAW"
bcftools stats -s - "$RAW" > "$VCF_DIR/raw_variants.stats.txt"   # QC (-s - = per-sample stats too)

msg "Done: $RAW"
msg "Samples in VCF: $(bcftools query -l "$RAW" | wc -l)"
grep "^SN" "$VCF_DIR/raw_variants.stats.txt" | cut -f3- | column -t -s$'\t'
