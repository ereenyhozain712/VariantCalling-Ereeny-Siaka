#!/bin/bash
# =============================================================================
#  02_trim.sh  -  fix quality encoding, remove the 3' adapter and bad ends
#
#  a) Quality encoding: these reads use the OLD Phred+64 encoding (FastQC:
#     "Encoding Illumina 1.5"). bwa, samtools and bcftools expect Phred+33,
#     so every quality character is shifted by -31 (e.g. 'Y' Q25 -> ':' Q25).
#  b) cutadapt
#     -a  adapter sequence to remove from the 3' end
#     -q  trim bases with quality < QUAL_TRIM from the 3' end
#     -m  discard reads shorter than MIN_LEN after trimming
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need cutadapt

mkdir -p "$TRIM_DIR"
[ "$(ls "$DEMUX_DIR"/*.fq 2>/dev/null | grep -vc "/unknown\.fq$")" -gt 0 ] || die "No demultiplexed files. Run 01_demultiplex.sh first."

# Phred+64 -> Phred+33 converter (only applied when PHRED_INPUT=64)
to_phred33() {
    if [ "$PHRED_INPUT" = "64" ]; then
        awk 'BEGIN { for (i = 64; i < 127; i++) m[sprintf("%c", i)] = sprintf("%c", i - 31) }
             NR % 4 == 0 { s = ""; n = length($0)
                           for (j = 1; j <= n; j++) s = s m[substr($0, j, 1)]
                           $0 = s }
             { print }' "$1"
    else
        cat "$1"
    fi
}

printf "sample\treads_in\treads_kept\n" > "$TRIM_DIR/trim_summary.tsv"

for fq in "$DEMUX_DIR"/*.fq; do
    [ "$(basename "$fq")" = unknown.fq ] && continue      # reads without a barcode: not a sample
    sample=$(basename "$fq" .fq)                      # e.g. FC20150701_1_BC09
    out="$TRIM_DIR/$sample.trim.fq.gz"
    log="$LOG_DIR/02_cutadapt_$sample.log"
    msg "cutadapt  $sample"
    to_phred33 "$fq" \
      | cutadapt -j "$THREADS" -a "$ADAPTER" -q "$QUAL_TRIM" -m "$MIN_LEN" \
                 -o "$out" - > "$log" 2>&1 \
      || die "cutadapt failed for $sample - see $log"
    # tell MultiQC which sample this log belongs to (input was read from a pipe)
    sed -i "s|^Command line parameters: \(.*\) -$|Command line parameters: \1 $sample.fq|" "$log"

    rin=$(grep -m1 "Total reads processed" "$log" | awk '{print $NF}' | tr -d ,)
    rout=$(grep -m1 "Reads written" "$log" | awk '{print $(NF-1)}' | tr -d ,)
    printf "%s\t%s\t%s\n" "$sample" "$rin" "$rout" >> "$TRIM_DIR/trim_summary.tsv"
done

msg "Done. Summary: $TRIM_DIR/trim_summary.tsv"
head -6 "$TRIM_DIR/trim_summary.tsv" | column -t
