#!/bin/bash
# =============================================================================
#  03_map.sh  -  align reads to the reference and make sorted, indexed BAMs
#
#  bwa mem ... | samtools sort ...   (a "pipe": no big intermediate SAM file)
#   -R  adds a read group (@RG) = sample name stored inside the BAM. bcftools
#       uses it as the sample (column) name in the VCF.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need bwa samtools

# ---- 1. Check that the reference is complete (this is what failed before!) ---
for ext in "" .fai .amb .ann .bwt .pac .sa; do
    [ -s "$REF$ext" ] || die "Missing reference file: $REF$ext
       A complete reference needs 7 files: .fa .fa.fai .fa.amb .fa.ann .fa.bwt .fa.pac .fa.sa"
done
msg "Reference OK: $REF"

ls "$TRIM_DIR"/*.trim.fq.gz >/dev/null 2>&1 || die "No trimmed files. Run 02_trim.sh first."
mkdir -p "$BAM_DIR"
: > "$BAM_DIR/bamlist.txt"                 # empty the list (no duplicates if re-run)
printf "sample\ttotal\tmapped\tpercent_mapped\n" > "$BAM_DIR/mapping_summary.tsv"

# ---- 2. Map every sample -----------------------------------------------------
for fq in "$TRIM_DIR"/*.trim.fq.gz; do
    sample=$(basename "$fq" .trim.fq.gz)         # FC20150701_1_BC09
    id=${sample#"$(basename "$RAW_FASTQ" | sed -E 's/\.(fastq|fq)(\.gz)?$//')_"}   # FC20150701_1_BC09 -> BC09 (short name for the VCF)
    bam="$BAM_DIR/$sample.bam"
    msg "bwa mem  $sample"

    bwa mem -t "$THREADS" -R "@RG\tID:$id\tSM:$id\tPL:$PLATFORM\tLB:$id" "$REF" "$fq" \
            2> "$LOG_DIR/03_bwa_$sample.log" \
      | samtools sort -@ 2 -o "$bam" - 2> "$LOG_DIR/03_sort_$sample.log" \
      || die "mapping failed for $sample - see $LOG_DIR/03_bwa_$sample.log"

    samtools index "$bam"
    samtools flagstat "$bam" > "$BAM_DIR/$sample.flagstat.txt"     # QC: mapping rate
    samtools stats    "$bam" > "$BAM_DIR/$sample.stats.txt"        # QC: detailed stats (MultiQC)
    echo "$bam" >> "$BAM_DIR/bamlist.txt"

    total=$(awk 'NR==1{print $1}' "$BAM_DIR/$sample.flagstat.txt")
    mapped=$(grep -m1 " mapped (" "$BAM_DIR/$sample.flagstat.txt" | awk '{print $1}')
    pct=$(grep -m1 " mapped (" "$BAM_DIR/$sample.flagstat.txt" | sed 's/.*(\([0-9.]*\)%.*/\1/')
    printf "%s\t%s\t%s\t%s\n" "$id" "$total" "$mapped" "$pct" >> "$BAM_DIR/mapping_summary.tsv"
done

msg "Done. $(wc -l < "$BAM_DIR/bamlist.txt") BAM files listed in $BAM_DIR/bamlist.txt"
head -6 "$BAM_DIR/mapping_summary.tsv" | column -t
