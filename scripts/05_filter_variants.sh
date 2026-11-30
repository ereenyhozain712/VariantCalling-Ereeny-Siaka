#!/bin/bash
# =============================================================================
#  05_filter_variants.sh  -  keep good-quality SNPs, then QC per sample
#
#  Filters are applied one after the other (values set in config.sh):
#    1. bi-allelic SNPs only               bcftools view -v snps -m2 -M2
#    2. QUAL >= MIN_QUAL                    (confidence that the site is variable)
#    3. INFO/DP >= MIN_DP                   (total read depth, all samples)
#    4. F_MISSING <= MAX_MISSING            (fraction of samples without a genotype)
#    5. MAF >= MIN_MAF                      (minor allele frequency; 0 = no filter)
#  Outputs: filtered_snps.vcf.gz, a genotype table and a per-sample QC table.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need bcftools

RAW="$VCF_DIR/raw_variants.vcf.gz"
OUT="$VCF_DIR/filtered_snps.vcf.gz"
[ -s "$RAW" ] || die "No $RAW. Run 04_call_variants.sh first."
TMP="$VCF_DIR/tmp_filter"; mkdir -p "$TMP"

count() { bcftools view -H "$1" | wc -l; }

msg "Filtering (one filter at a time) ..."
bcftools view -v snps -m2 -M2 -Ob -o "$TMP/f1.bcf" "$RAW"
bcftools view -i "QUAL>=$MIN_QUAL"          -Ob -o "$TMP/f2.bcf" "$TMP/f1.bcf"
bcftools view -i "INFO/DP>=$MIN_DP"         -Ob -o "$TMP/f3.bcf" "$TMP/f2.bcf"
bcftools view -i "F_MISSING<=$MAX_MISSING"  -Ob -o "$TMP/f4.bcf" "$TMP/f3.bcf"
bcftools view -i "MAF>=$MIN_MAF"            -Oz -o "$OUT"        "$TMP/f4.bcf"
bcftools index -f "$OUT"

# ---- Filter funnel: how many variants survive each filter ---------------------
{
  printf "%-42s %9s\n" "Filter step" "Variants"
  printf "%-42s %9d\n" "0. Raw variants (SNPs + indels)"          "$(count "$RAW")"
  printf "%-42s %9d\n" "1. Bi-allelic SNPs"                       "$(count "$TMP/f1.bcf")"
  printf "%-42s %9d\n" "2. + QUAL >= $MIN_QUAL"                   "$(count "$TMP/f2.bcf")"
  printf "%-42s %9d\n" "3. + total depth DP >= $MIN_DP"           "$(count "$TMP/f3.bcf")"
  printf "%-42s %9d\n" "4. + missing data <= $MAX_MISSING"        "$(count "$TMP/f4.bcf")"
  printf "%-42s %9d\n" "5. + MAF >= $MIN_MAF   (final)"           "$(count "$OUT")"
} | tee "$VCF_DIR/filter_funnel.txt"
rm -rf "$TMP"

NSNP=$(count "$OUT")
[ "$NSNP" -gt 0 ] || die "No SNP left after filtering - relax the filters in config.sh"

# ---- Genotype table: one row per SNP, one column per sample --------------------
{
  printf "CHROM\tPOS\tREF\tALT\tQUAL"; bcftools query -l "$OUT" | awk '{printf "\t%s",$0}'; printf "\n"
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%GT]\n' "$OUT"
} > "$VCF_DIR/filtered_snps_genotypes.tsv"

# ---- QC per sample: missing genotypes and heterozygosity -----------------------
bcftools stats -s - "$OUT" > "$VCF_DIR/filtered_snps.stats.txt"
{
  printf "sample\thom_ref\thom_alt\thet\tmissing\tpct_missing\tpct_het\n"
  grep "^PSC" "$VCF_DIR/filtered_snps.stats.txt" | awk -v n="$NSNP" '
      { called = $4 + $5 + $6; miss = n - called
        printf "%s\t%d\t%d\t%d\t%d\t%.1f\t%.1f\n", $3, $4, $5, $6, miss, 100*miss/n, (called ? 100*$6/called : 0) }'
} > "$VCF_DIR/filtered_snps_per_sample.tsv"

echo
msg "Final SNP set : $OUT  ($NSNP SNPs)"
msg "Genotype table: $VCF_DIR/filtered_snps_genotypes.tsv"
msg "Per-sample QC : $VCF_DIR/filtered_snps_per_sample.tsv"
