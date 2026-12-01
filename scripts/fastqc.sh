#!/bin/bash
# =============================================================================
#  fastqc.sh  -  quality control of the reads with FastQC
#
#  bash fastqc.sh raw      -> the raw pooled FASTQ (before any processing)
#  bash fastqc.sh trimmed  -> the cleaned FASTQ of every sample (after 02_trim.sh)
#
#  FastQC checks quality along the reads, length, GC content, adapter content
#  and over-represented sequences. Raw: tells us what to clean. Trimmed: shows
#  that the cleaning worked (Adapter Content should now PASS).
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need fastqc

case "${1:-}" in
    raw)
        files=("$RAW_FASTQ")
        out="$QC_DIR/fastqc_raw"; log="$LOG_DIR/00_fastqc_raw.log" ;;
    trimmed)
        ls "$TRIM_DIR"/*.trim.fq.gz >/dev/null 2>&1 || die "No trimmed files. Run 02_trim.sh first."
        files=("$TRIM_DIR"/*.trim.fq.gz)
        out="$QC_DIR/fastqc_trimmed"; log="$LOG_DIR/02_fastqc_trimmed.log" ;;
    *)  die "Usage: bash fastqc.sh raw|trimmed" ;;
esac

mkdir -p "$out"
msg "FastQC on ${#files[@]} file(s) ..."
# --outdir (long form of -o) works with every FastQC version
fastqc -t "$THREADS" --outdir "$out" "${files[@]}" > "$log" 2>&1 \
    || die "FastQC failed - see $log"
msg "Done. Reports: $out/"
