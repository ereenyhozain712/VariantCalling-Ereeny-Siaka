#!/bin/bash
# =============================================================================
#  06_annotate_snpeff.sh  -  functional annotation of the filtered SNPs (bonus)
#
#  SnpEff predicts the effect of each SNP on the genes (intergenic, intron,
#  synonymous, missense, stop gained ...) and its impact (HIGH / MODERATE /
#  LOW / MODIFIER).
#  a) Build a SnpEff database from the reference FASTA + the gene annotation
#     GFF3 found in annotation/ (only the first time, then reused).
#     Ensembl names chromosomes 1..20, our FASTA Chr01..Chr20: the GFF names
#     are converted (1 -> Chr01) so that SnpEff finds the genes.
#  b) Annotate filtered_snps.vcf.gz -> annotated_snps.vcf.gz (INFO field ANN).
#  This is a bonus step: if it cannot run, it writes a WARNING and exits
#  normally, so the pipeline still finishes (the VCF of step 05 is unchanged).
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
warn() { msg "WARNING: $*"; }

VCF="$VCF_DIR/filtered_snps.vcf.gz"
[ -s "$VCF" ] || die "No $VCF. Run 05_filter_variants.sh first."
[ -n "$GFF" ] || { warn "No gene annotation (*.gff3.gz) in annotation/: annotation skipped"; exit 0; }
command -v snpEff >/dev/null 2>&1 || { warn "snpEff not installed (conda env update -f environment.yml): annotation skipped"; exit 0; }

DB="custom_$(basename "${REF%.*}")"              # e.g. custom_Gmax_275_v2.0
DATA="$ANN_DIR/snpeff_data"
mkdir -p "$DATA/$DB"
# small SnpEff config: where the database is and its name
printf "data.dir = %s/\n%s.genome : %s\n" "$DATA" "$DB" "$DB" > "$DATA/snpEff.config"

# ---- a) Build the database (only once) -----------------------------------------
if [ ! -s "$DATA/$DB/snpEffectPredictor.bin" ]; then
    msg "Gene annotation: $GFF"
    ln -sf "$REF" "$DATA/$DB/sequences.fa"
    # convert GFF chromosome names to the FASTA names when they differ only by "Chr" + 2 digits
    gzip -cdf "$GFF" | awk -F'\t' -v OFS='\t' '
        NR == FNR { inref[$1] = 1; next }                      # names in the reference (.fai)
        function fix(x,  c) { if (!(x in inref) && x ~ /^[0-9]+$/) { c = sprintf("Chr%02d", x); if (c in inref) return c }; return x }
        /^##sequence-region/ { split($0, a, " "); print a[1], fix(a[2]), a[3], a[4]; next }
        /^#/ { print; next }
        { $1 = fix($1); print }' "$REF.fai" - > "$DATA/$DB/genes.gff"
    n=$(awk -F'\t' 'NR==FNR{inref[$1]=1; next} !/^#/ && ($1 in inref){c++} END{print c+0}' "$REF.fai" "$DATA/$DB/genes.gff")
    msg "GFF features on reference sequences: $n"
    [ "$n" -gt 0 ] || { warn "GFF chromosome names do not match the reference: annotation skipped"; exit 0; }

    msg "Building SnpEff database $DB (a few minutes, only the first time) ..."
    snpEff -Xmx"$SNPEFF_MEM" build -c "$DATA/snpEff.config" -gff3 -noCheckCds -noCheckProtein -v "$DB" \
        > "$LOG_DIR/06_snpeff_build.log" 2>&1 \
        || { warn "SnpEff database build failed - see $LOG_DIR/06_snpeff_build.log (memory? change SNPEFF_MEM in config.sh)"; exit 0; }
fi

# ---- b) Annotate the filtered SNPs ---------------------------------------------------
msg "Annotating $(bcftools view -H "$VCF" | wc -l) SNPs ..."
bcftools view "$VCF" \
  | snpEff -Xmx"$SNPEFF_MEM" ann -c "$DATA/snpEff.config" \
           -stats "$ANN_DIR/snpeff_summary.html" -csvStats "$ANN_DIR/snpeff_summary.csv" "$DB" \
           2> "$LOG_DIR/06_snpeff.log" \
  | bcftools view -Oz -o "$ANN_DIR/annotated_snps.vcf.gz" \
  || { warn "SnpEff annotation failed - see $LOG_DIR/06_snpeff.log"; exit 0; }
bcftools index -f "$ANN_DIR/annotated_snps.vcf.gz"

# ---- Small tables: number of SNPs per effect and per impact ------------------------
bcftools query -f '%INFO/ANN\n' "$ANN_DIR/annotated_snps.vcf.gz" | cut -d'|' -f2 | tr '&' '\n' \
    | sort | uniq -c | sort -k1,1nr | awk '{print $2"\t"$1}' > "$ANN_DIR/effects_count.tsv" || true
bcftools query -f '%INFO/ANN\n' "$ANN_DIR/annotated_snps.vcf.gz" | cut -d'|' -f3 \
    | sort | uniq -c | sort -k1,1nr | awk '{print $2"\t"$1}' > "$ANN_DIR/impact_count.tsv" || true

msg "Done. Annotated VCF: $ANN_DIR/annotated_snps.vcf.gz"
msg "Impact of the SNPs:"; cat "$ANN_DIR/impact_count.tsv"
