#!/usr/bin/env bash
###############################################################################
#  main.sh  —  BVG-7003 Assignment 2: automated variant-calling pipeline
#
#  ONE command runs every step, from raw FASTQ to a filtered and annotated VCF:
#
#      bash main.sh              # whole pipeline
#      bash main.sh --from 7     # restart from step 7 (after fixing an error)
#      bash main.sh --rmdup      # also remove PCR duplicates in step 6 (not for GBS)
#
#  Each step is a small script in scripts/; all paths and parameters are in
#  scripts/config.sh. main.sh only runs the steps in order, stops at the first
#  error, and writes everything to results/logs/main.log.
###############################################################################
set -Eeuo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS="$ROOT/scripts"

# ---- Options -------------------------------------------------------------------
FROM=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --from)    FROM="${2:?--from needs a step number}"; shift 2 ;;
        --rmdup)   export REMOVE_DUPLICATES=1; shift ;;     # read by config.sh
        -h|--help) sed -n '2,13p' "$0" | sed 's/^#//'; exit 0 ;;
        *) echo "Unknown option: $1 (see: bash main.sh --help)"; exit 1 ;;
    esac
done

# ---- Paths from scripts/config.sh (read the same way as the step scripts) --------
[[ -f "$SCRIPTS/config.sh" ]] || { echo "ERROR: scripts/config.sh not found"; exit 1; }
eval "$(cd "$SCRIPTS" && bash -c 'source ./config.sh >/dev/null 2>&1
        for v in RAW_FASTQ BARCODES LOG_DIR; do printf "%s=%q\n" "$v" "${!v}"; done' ./config_reader)"
mkdir -p "$LOG_DIR"

# ---- Logging: screen output is also saved in results/logs/main.log ----------------
exec > >(tee -a "$LOG_DIR/main.log") 2>&1
log() { echo "[$(date '+%F %T')] $*"; }
die() { log "ERROR: $*"; exit 1; }

STEP=0; TITLE="start-up"
on_error() {
    local code=$?
    [[ "$BASHPID" == "$$" ]] || exit "$code"
    echo
    log "ERROR: pipeline stopped at step $STEP - $TITLE (exit code $code)"
    log "       Read the logs in $LOG_DIR/ and the Troubleshooting section of WIKI.md."
    log "       After fixing the problem, restart with: bash main.sh --from $STEP"
    exit "$code"
}
trap on_error ERR

# run_step N "title" script [argument]: runs scripts/<script> from inside scripts/
run_step() {
    STEP="$1"; TITLE="$2"; shift 2
    if (( STEP < FROM )); then log "Step $STEP - $TITLE: skipped (--from $FROM)"; return 0; fi
    echo; log "==================== Step $STEP - $TITLE ===================="
    local t0=$SECONDS
    ( cd "$SCRIPTS" && bash "$@" )
    log "Step $STEP done in $(( SECONDS - t0 )) s"
}

log "BVG-7003 variant-calling pipeline  (repository: $ROOT)"
log "Command: bash main.sh $*"

# ---- Step 0a: software and input data -------------------------------------------
check_inputs() {
    local t missing=()
    for t in fastqc multiqc sabre cutadapt bwa samtools bcftools curl; do
        command -v "$t" >/dev/null 2>&1 || missing+=("$t")
    done
    [[ ${#missing[@]} -eq 0 ]] || die "Missing software: ${missing[*]}. Did you run: conda activate varcall ?"
    [[ -s "$RAW_FASTQ" ]] || die "Raw FASTQ not found: $RAW_FASTQ (see RAW_FASTQ in scripts/config.sh)"
    [[ -s "$BARCODES"  ]] || die "Barcode file not found: $BARCODES (see BARCODES in scripts/config.sh)"
    if grep -q $'\r' "$BARCODES"; then die "Barcode file has Windows line endings: sed -i 's/\r\$//' $BARCODES"; fi
    log "Software and input data OK"
}
(( FROM > 0 )) || { STEP=0; TITLE="Checks"; check_inputs; }

# ---- The pipeline -----------------------------------------------------------------
#        N   title                                        script in scripts/
run_step 0  "Reference genome (download if missing)"     00_download_reference.sh
run_step 1  "FastQC on raw reads"                         fastqc.sh raw
run_step 2  "Demultiplexing (sabre)"                      01_demultiplex.sh
run_step 3  "Quality conversion + trimming (cutadapt)"    02_trim.sh
run_step 4  "FastQC on trimmed reads"                     fastqc.sh trimmed
run_step 5  "Alignment (bwa mem + samtools)"              03_map.sh
run_step 6  "BAM post-processing (clean / dedup)"         03b_clean_bam.sh
run_step 7  "Variant calling (bcftools)"                  04_call_variants.sh
run_step 8  "Filtering + genotype table (bcftools)"       05_filter_variants.sh
run_step 9  "Functional annotation (SnpEff, bonus)"       06_annotate_snpeff.sh
run_step 10 "MultiQC report + summary"                    07_report.sh

STEP=done; TITLE=finished
echo; log "Pipeline finished successfully in $SECONDS s."
