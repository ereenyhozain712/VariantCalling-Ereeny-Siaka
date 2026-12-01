#!/bin/bash
# =============================================================================
#  03b_clean_bam.sh  -  post-processing of the BAM files made by 03_map.sh
#
#  a) Cleaning: samtools view -F CLEAN_FLAGS removes unmapped (flag 4) and
#     secondary (flag 256) alignments: not used for variant calling.
#  b) Optional duplicate removal (REMOVE_DUPLICATES=1, or bash main.sh --rmdup):
#     samtools collate | fixmate -m | sort | markdup -r
#     OFF by default: in GBS all reads of a locus start at the same restriction
#     site, so real independent reads look like PCR duplicates.
#  c) Re-index. The samtools stats/flagstat of 03_map.sh are KEPT (made before
#     cleaning), so MultiQC still shows the real mapping rate.
#  The before/after table ends with "_mqc.tsv": MultiQC shows it as a section.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need samtools

[ -s "$BAM_DIR/bamlist.txt" ] || die "No bamlist.txt. Run 03_map.sh first."
SUMMARY="$BAM_DIR/postprocessing_summary_mqc.tsv"
{
  echo "# id: 'bam_postprocessing'"
  echo "# section_name: 'BAM post-processing (03b_clean_bam.sh)'"
  echo "# description: 'Alignments per sample before and after cleaning (samtools view -F $CLEAN_FLAGS: unmapped and secondary removed), and PCR duplicates removed (only when REMOVE_DUPLICATES=1).'"
  echo "# plot_type: 'table'"
  printf "Sample\tAlignments before cleaning\tAlignments after cleaning\tRemoved\tDuplicates removed\n"
} > "$SUMMARY"

msg "Cleaning BAM files (samtools view -F $CLEAN_FLAGS; duplicate removal: $([ "$REMOVE_DUPLICATES" = 1 ] && echo yes || echo no))"
while IFS= read -r bam; do
    [ -n "$bam" ] || continue
    sample=$(basename "$bam" .bam)
    before=$(samtools view -c "$bam")

    # a) keep mapped, primary alignments only
    samtools view -@ "$THREADS" -b -F "$CLEAN_FLAGS" -o "$bam.clean.bam" "$bam"

    # b) optional duplicate removal
    dup=0
    if [ "$REMOVE_DUPLICATES" = 1 ]; then
        samtools collate -@ "$THREADS" -O "$bam.clean.bam" "$bam.tmp" \
          | samtools fixmate -m - - \
          | samtools sort -@ "$THREADS" - \
          | samtools markdup -r -s - "$bam.dedup.bam" 2> "$LOG_DIR/03_markdup_$sample.log" \
          || die "duplicate removal failed for $sample - see $LOG_DIR/03_markdup_$sample.log"
        dup=$(awk -F: '/DUPLICATE TOTAL/{gsub(/ /,"",$2); print $2}' "$LOG_DIR/03_markdup_$sample.log")
        mv "$bam.dedup.bam" "$bam.clean.bam"
    fi

    # c) replace the BAM by the cleaned one and re-index it
    mv "$bam.clean.bam" "$bam"
    samtools index "$bam"

    after=$(samtools view -c "$bam")
    printf "%s\t%s\t%s\t%s\t%s\n" "$sample" "$before" "$after" "$((before - after))" "${dup:-0}" >> "$SUMMARY"
done < "$BAM_DIR/bamlist.txt"

msg "Done. Summary: $SUMMARY"
grep -v '^#' "$SUMMARY" | head -6 | column -t -s$'\t' || true
