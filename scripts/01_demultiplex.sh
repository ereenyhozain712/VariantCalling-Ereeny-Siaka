#!/bin/bash
# =============================================================================
#  01_demultiplex.sh  -  split the pooled FASTQ into one FASTQ per sample
#  Tool: sabre (single-end mode). Sabre finds the barcode at the START of each
#  read, removes it, and writes the read into the file named in the barcode
#  file. Reads without a known barcode go to unknown.fq.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need sabre

[ -s "$RAW_FASTQ" ] || die "Input FASTQ not found: $RAW_FASTQ"
[ -s "$BARCODES" ]  || die "Barcode file not found: $BARCODES"

mkdir -p "$DEMUX_DIR"
cd "$DEMUX_DIR"            # sabre writes the per-sample files in the current folder
rm -f ./*.fq               # start clean if the script is run twice

msg "Demultiplexing $(basename "$RAW_FASTQ") with $(wc -l < "$BARCODES") barcodes ..."
sabre se -f "$RAW_FASTQ" -b "$BARCODES" -u unknown.fq > "$LOG_DIR/01_sabre.log" 2>&1 \
    || die "sabre failed - see $LOG_DIR/01_sabre.log"

# Summary table: number of reads per sample (4 lines per read in FASTQ)
{
  printf "file\treads\n"
  for f in *.fq; do printf "%s\t%d\n" "$f" $(( $(wc -l < "$f") / 4 )); done
} > reads_per_sample.tsv

msg "Done. Reads per sample (top 5 and unknown):"
sort -k2,2nr reads_per_sample.tsv | head -6 | column -t || true
grep unknown reads_per_sample.tsv || true
msg "Note: many 'unknown' reads is NORMAL here: the sequencing run contained more"
msg "      samples than the 48 barcodes listed in the barcode file."
msg "Full table: $DEMUX_DIR/reads_per_sample.tsv"
