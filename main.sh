#!/usr/bin/env bash
###############################################################################
#  main.sh  —  BVG-7003 Assignment 2: automated variant-calling pipeline
#
#  ONE command runs the whole pipeline, from raw FASTQ to a filtered (and
#  optionally annotated) VCF, with no manual intervention:
#
#      bash main.sh
#
#  main.sh calls the step scripts in scripts/ (parameters in scripts/config.sh)
#  and adds the extra steps needed for a complete, automated pipeline:
#
#   Step  What                                          Done by
#   ----  --------------------------------------------  ---------------------------
#    0    Checks + reference download (GitHub release)  main.sh
#    1    FastQC on the raw reads                       main.sh
#    2    Demultiplexing (sabre)                        scripts/01_demultiplex.sh
#    3    Phred conversion + trimming (cutadapt)        scripts/02_trim.sh
#    4    FastQC on the trimmed reads                   main.sh
#    5    Alignment (bwa mem | samtools sort, index)    scripts/03_map.sh
#    6    BAM post-processing (clean, opt. dedup)       main.sh
#    7    Variant calling (bcftools mpileup | call)     scripts/04_call_variants.sh
#    8    Filtering + genotype table                    scripts/05_filter_variants.sh
#    9    Functional annotation (SnpEff, bonus)         main.sh  (automatic if annotation/*.gff3* exists)
#   10    MultiQC report + run summary                  main.sh
#
#  Options:
#    --from N            restart from step N (e.g. after fixing an error)
#    --rmdup             remove PCR duplicates in step 6 (NOT advised for GBS)
#    --snpeff-gff FILE   use this GFF3 instead of the one in annotation/
#    --snpeff-db NAME    annotate with a prebuilt SnpEff database
#    --chr-map FILE      rename chromosomes (old<TAB>new) before SnpEff
#    -h, --help          show this help
#
#  Run it from anywhere: all paths are found relative to this file.
###############################################################################

set -Eeuo pipefail
export LC_ALL=C

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # repository root
SCRIPTS="$ROOT/scripts"                                 # step scripts + config.sh

# ---- Settings of the extra steps (the main parameters are in scripts/config.sh) --
REF_RELEASE_TAG="reference-genome-v1"  # GitHub release holding the 7 reference files
CLEAN_FLAGS="0x104"                    # step 6: remove unmapped (0x4) + secondary (0x100) alignments
REMOVE_DUPLICATES=0                    # step 6: 1 = samtools markdup -r (keep 0 for GBS)
SNPEFF_GFF=""; SNPEFF_DB=""; CHR_MAP=""; SNPEFF_MEM="6g"   # Java memory for SnpEff
FROM=0

usage() { sed -n '2,36p' "$0" | sed 's/^#\{1\} \{0,1\}//'; }

while [[ $# -gt 0 ]]; do
    case "$1" in
        --from)        FROM="${2:?--from needs a step number}"; shift 2 ;;
        --rmdup)       REMOVE_DUPLICATES=1; shift ;;
        --snpeff-gff)  SNPEFF_GFF="${2:?}"; shift 2 ;;
        --snpeff-db)   SNPEFF_DB="${2:?}"; shift 2 ;;
        --chr-map)     CHR_MAP="${2:?}"; shift 2 ;;
        -h|--help)     usage; exit 0 ;;
        *) echo "Unknown option: $1 (see: bash main.sh --help)"; exit 1 ;;
    esac
done

###############################################################################
# Read the paths and parameters from scripts/config.sh
# config.sh is read exactly as the step scripts read it (from inside scripts/),
# so main.sh and the step scripts always use the same values.
###############################################################################
[[ -f "$SCRIPTS/config.sh" ]] || { echo "ERROR: $SCRIPTS/config.sh not found"; exit 1; }
CONFIG_VARS=(RAW_FASTQ BARCODES REF THREADS DEMUX_DIR TRIM_DIR BAM_DIR VCF_DIR LOG_DIR)
eval "$(cd "$SCRIPTS" && bash -c '
    source ./config.sh >/dev/null 2>&1
    for v in "$@"; do
        val="${!v-}"
        # make relative paths absolute (relative to scripts/, like in the step scripts)
        [[ "$v" != THREADS && -n "$val" && "$val" != /* ]] && val="$PWD/$val"
        printf "%s=%q\n" "$v" "$val"
    done' ./config_reader "${CONFIG_VARS[@]}")"
for v in "${CONFIG_VARS[@]}"; do
    [[ -n "${!v}" ]] || { echo "ERROR: variable $v is not defined in scripts/config.sh"; exit 1; }
done
RESULTS="$(dirname "$DEMUX_DIR")"      # results/ (parent of results/01_demux)
QC_DIR="$RESULTS/qc"
ANN_DIR="$RESULTS/05_annotation"
mkdir -p "$LOG_DIR" "$QC_DIR"

###############################################################################
# Logging: everything on screen is also written to results/logs/main.log
###############################################################################
MAIN_LOG="$LOG_DIR/main.log"
exec > >(tee -a "$MAIN_LOG") 2>&1

CURRENT="start-up"
log()  { echo "[$(date '+%F %T')] $*"; }
warn() { echo "[$(date '+%F %T')] WARNING: $*"; }
die()  { echo "[$(date '+%F %T')] ERROR: $*"; exit 1; }
on_error() {
    local code=$?
    [[ "$BASHPID" == "$$" ]] || exit "$code"
    echo
    log "ERROR: pipeline stopped at: $CURRENT (exit code $code)"
    log "       Read the logs in $LOG_DIR/ and the Troubleshooting section of WIKI.md."
    log "       After fixing the problem, restart from this step with: bash main.sh --from ${STEP:-0}"
    exit "$code"
}
trap on_error ERR

# run_step N "title" command... : runs one step, skips it if N < --from, times it
run_step() {
    STEP="$1"; local title="$2"; shift 2
    CURRENT="Step $STEP - $title"
    if (( STEP < FROM )); then log "Step $STEP - $title: skipped (--from $FROM)"; return 0; fi
    echo; log "==================== Step $STEP - $title ===================="
    local t0=$SECONDS
    "$@"
    log "Step $STEP done in $(( SECONDS - t0 )) s"
}
# step scripts are run from inside scripts/, exactly like in the W11 exercise
run_script() { ( cd "$SCRIPTS" && bash "$1" ); }
# absolute path of a file listed by a step script (paths may be relative to scripts/)
abs_from_scripts() { [[ "$1" == /* ]] && echo "$1" || echo "$SCRIPTS/$1"; }

log "BVG-7003 variant-calling pipeline - main.sh"
log "Repository: $ROOT"
log "Command: bash main.sh $*"

###############################################################################
# STEP 0 — Checks: software, input data, reference genome (download if needed)
###############################################################################
download_reference() {
    # The 7 reference files are too big for Git (100 MB limit per file), so they are
    # attached to the GitHub release $REF_RELEASE_TAG of this repository.
    local dest base url repo f
    dest="$(dirname "$REF")"; base="$(basename "$REF")"; mkdir -p "$dest"
    url="$(git -C "$ROOT" remote get-url origin 2>/dev/null || true)"
    repo="$(echo "$url" | sed -E 's#^(https://([^@/]+@)?github\.com/|git@github\.com:)##; s#/$##; s#\.git$##')"
    [[ "$repo" =~ ^[^/]+/[^/]+$ ]] || die "Cannot find the GitHub repository (git remote). Download the 7 files from the Releases page into $dest/"
    log "Downloading the reference from https://github.com/$repo/releases/tag/$REF_RELEASE_TAG (2.7 GB, first run only)"
    for f in "$base" "$base.fai" "$base.amb" "$base.ann" "$base.bwt" "$base.pac" "$base.sa"; do
        [[ -s "$dest/$f" ]] && { log "  already present: $f"; continue; }
        log "  downloading $f ..."
        curl -fL --retry 3 -sS -o "$dest/$f.part" \
             "https://github.com/$repo/releases/download/$REF_RELEASE_TAG/$f" 2>> "$LOG_DIR/00_download_reference.log" \
            || die "Download of $f failed (repository private? no internet?) - see $LOG_DIR/00_download_reference.log"
        mv "$dest/$f.part" "$dest/$f"
    done
}

step0_checks() {
    # Software (all installed by: conda env create -f environment.yml)
    local tools=(fastqc multiqc sabre cutadapt bwa samtools bcftools curl) missing=()
    for t in "${tools[@]}"; do command -v "$t" >/dev/null 2>&1 || missing+=("$t"); done
    [[ ${#missing[@]} -eq 0 ]] || die "Missing software: ${missing[*]}. Did you run: conda activate varcall ?"
    log "Software OK: $(samtools --version | head -1), $(bcftools --version | head -1), cutadapt $(cutadapt --version)"

    # Input data (in data/, committed in the repository)
    [[ -s "$RAW_FASTQ" ]] || die "Raw FASTQ not found: $RAW_FASTQ (check RAW_FASTQ in scripts/config.sh)"
    [[ -s "$BARCODES"  ]] || die "Barcode file not found: $BARCODES (check BARCODES in scripts/config.sh)"
    if grep -q $'\r' "$BARCODES"; then die "Barcode file has Windows line endings: sed -i 's/\r\$//' $BARCODES"; fi
    log "Raw reads: $RAW_FASTQ ($(gzip -cdf "$RAW_FASTQ" | awk 'END{print NR/4}') reads)"
    log "Barcodes : $BARCODES ($(grep -cv '^\s*$' "$BARCODES") samples)"

    # Reference genome: 7 files; downloaded from the GitHub release if missing
    local ext need_dl=0
    for ext in "" .fai .amb .ann .bwt .pac .sa; do [[ -s "$REF$ext" ]] || need_dl=1; done
    [[ "$need_dl" -eq 1 ]] && download_reference
    for ext in "" .fai .amb .ann .bwt .pac .sa; do
        [[ -s "$REF$ext" ]] || die "Missing reference file: $REF$ext"
    done
    log "Reference OK: $REF (+ .fai and 5 BWA index files)"
}
run_step 0 "Checks and reference genome" step0_checks

###############################################################################
# STEP 1 — FastQC on the raw reads (quality, GC, length, adapters, overrepresented)
###############################################################################
step1_fastqc_raw() {
    mkdir -p "$QC_DIR/fastqc_raw"
    fastqc -t "$THREADS" --outdir "$QC_DIR/fastqc_raw" "$RAW_FASTQ" > "$LOG_DIR/00_fastqc_raw.log" 2>&1
    log "Report: $QC_DIR/fastqc_raw/"
}
run_step 1 "FastQC on raw reads" step1_fastqc_raw

###############################################################################
# STEP 2-3 — Demultiplexing and trimming (your step scripts)
###############################################################################
run_step 2 "Demultiplexing (scripts/01_demultiplex.sh)" run_script 01_demultiplex.sh
run_step 3 "Quality conversion + trimming (scripts/02_trim.sh)" run_script 02_trim.sh

###############################################################################
# STEP 4 — FastQC on the trimmed reads (adapter content should now PASS)
###############################################################################
step4_fastqc_trimmed() {
    mkdir -p "$QC_DIR/fastqc_trimmed"
    fastqc -t "$THREADS" --outdir "$QC_DIR/fastqc_trimmed" "$TRIM_DIR"/*.trim.fq.gz > "$LOG_DIR/02_fastqc_trimmed.log" 2>&1
    log "Reports: $QC_DIR/fastqc_trimmed/ ($(ls "$TRIM_DIR"/*.trim.fq.gz | wc -l | tr -d ' ') samples)"
}
run_step 4 "FastQC on trimmed reads" step4_fastqc_trimmed

###############################################################################
# STEP 5 — Alignment (your step script: bwa mem | samtools sort, index, flagstat)
###############################################################################
run_step 5 "Alignment (scripts/03_map.sh)" run_script 03_map.sh

###############################################################################
# STEP 6 — BAM post-processing
#   - cleaning: remove unmapped and secondary alignments (samtools view -F 0x104)
#   - optional duplicate removal (--rmdup): collate | fixmate -m | sort | markdup -r
#     OFF by default: in GBS all reads of a locus start at the same restriction
#     site, so real reads look like PCR duplicates.
#   - re-index. The samtools stats of 03_map.sh are kept (real mapping rate)
###############################################################################
step6_postprocess() {
    # The "_mqc.tsv" ending makes MultiQC show this table as its own section in the report
    local summary="$BAM_DIR/postprocessing_summary_mqc.tsv" line bam s before after dup
    {
        echo "# id: 'bam_postprocessing'"
        echo "# section_name: 'BAM post-processing (main.sh step 6)'"
        echo "# description: 'Alignments per sample before and after cleaning (samtools view -F $CLEAN_FLAGS: unmapped and secondary removed) and PCR duplicates removed (only with --rmdup).'"
        echo "# plot_type: 'table'"
        printf "Sample\tAlignments before cleaning\tAlignments after cleaning\tRemoved\tDuplicates removed\n"
    } > "$summary"
    while IFS= read -r line; do
        [[ -z "$line" ]] && continue
        bam="$(abs_from_scripts "$line")"; s="$(basename "$bam" .bam)"
        before=$(samtools view -c "$bam")
        samtools view -@ "$THREADS" -b -F "$CLEAN_FLAGS" -o "$bam.clean.bam" "$bam"
        dup=0
        if [[ "$REMOVE_DUPLICATES" -eq 1 ]]; then
            samtools collate -@ "$THREADS" -O "$bam.clean.bam" "$bam.tmp" \
              | samtools fixmate -m - - | samtools sort -@ "$THREADS" - \
              | samtools markdup -r -s - "$bam.dedup.bam" 2> "$LOG_DIR/03_markdup_$s.log"
            dup=$(awk -F: '/DUPLICATE TOTAL/{gsub(/ /,"",$2); print $2}' "$LOG_DIR/03_markdup_$s.log")
            mv "$bam.dedup.bam" "$bam.clean.bam"
        fi
        mv "$bam.clean.bam" "$bam"
        samtools index "$bam"
        # samtools stats/flagstat from 03_map.sh are KEPT (made before cleaning), so
        # MultiQC still shows the real mapping rate including unmapped reads.
        after=$(samtools view -c "$bam")
        printf "%s\t%s\t%s\t%s\t%s\n" "$s" "$before" "$after" "$((before - after))" "${dup:-0}" >> "$summary"
    done < "$BAM_DIR/bamlist.txt"
    log "Cleaned $(grep -vc -e '^#' -e '^Sample' "$summary") BAM files (flags removed: $CLEAN_FLAGS, duplicates removed: $([[ $REMOVE_DUPLICATES -eq 1 ]] && echo yes || echo no))"
    log "Summary: $summary"
}
run_step 6 "BAM post-processing (clean / dedup / index)" step6_postprocess

###############################################################################
# STEP 7-8 — Variant calling and filtering (your step scripts)
###############################################################################
run_step 7 "Variant calling (scripts/04_call_variants.sh)" run_script 04_call_variants.sh
run_step 8 "Filtering + genotype table (scripts/05_filter_variants.sh)" run_script 05_filter_variants.sh

###############################################################################
# STEP 9 — Functional annotation with SnpEff (bonus)
#   Predicts the effect of each SNP on genes (intergenic, intron, synonymous,
#   missense, stop gained ...) and its impact (HIGH/MODERATE/LOW/MODIFIER).
#   Runs AUTOMATICALLY when a gene annotation (GFF3) is in annotation/:
#     a SnpEff database is built from the reference FASTA + this GFF3, then the
#     filtered SNPs are annotated. Other choices: --snpeff-gff FILE, or
#     --snpeff-db NAME (prebuilt database, + --chr-map if names differ).
#   Chromosome names: if the GFF uses 1, 2 ... and the FASTA Chr01, Chr02 ...
#   (Ensembl vs Phytozome), the GFF names are converted automatically.
#   This step is a bonus: if it fails, a WARNING is written and the pipeline
#   still finishes (the VCF of step 8 is not affected).
###############################################################################
step9_snpeff() {
    # Which annotation? (option, or the first GFF3 found in annotation/)
    if [[ -z "$SNPEFF_GFF$SNPEFF_DB" ]]; then
        SNPEFF_GFF="$(ls "$ROOT"/annotation/*.gff3.gz "$ROOT"/annotation/*.gff3 "$ROOT"/annotation/*.gff.gz "$ROOT"/annotation/*.gff 2>/dev/null | head -1 || true)"
    fi
    if [[ -z "$SNPEFF_GFF$SNPEFF_DB" ]]; then
        log "No gene annotation in annotation/ and no --snpeff-db: annotation skipped"; return 0
    fi
    command -v snpEff >/dev/null 2>&1 || { warn "snpEff not installed (conda env update -f environment.yml): annotation skipped"; return 0; }

    local vcf="$VCF_DIR/filtered_snps.vcf.gz" in db cfg=() dbdir n
    mkdir -p "$ANN_DIR"; in="$vcf"
    if [[ -n "$CHR_MAP" ]]; then
        bcftools annotate --rename-chrs "$CHR_MAP" -Oz -o "$ANN_DIR/renamed.vcf.gz" "$vcf" \
            || { warn "chromosome renaming failed: annotation skipped"; return 0; }
        in="$ANN_DIR/renamed.vcf.gz"
    fi

    if [[ -n "$SNPEFF_GFF" ]]; then
        [[ -s "$SNPEFF_GFF" ]] || { warn "GFF file not found: $SNPEFF_GFF - annotation skipped"; return 0; }
        db="custom_$(basename "${REF%.*}")"
        dbdir="$ANN_DIR/snpeff_data/$db"
        mkdir -p "$dbdir"
        printf "data.dir = %s/\n%s.genome : %s\n" "$ANN_DIR/snpeff_data" "$db" "$db" > "$ANN_DIR/snpeff_data/snpEff.config"
        cfg=(-c "$ANN_DIR/snpeff_data/snpEff.config")
        if [[ ! -s "$dbdir/snpEffectPredictor.bin" ]]; then
            log "Gene annotation: $SNPEFF_GFF"
            ln -sf "$REF" "$dbdir/sequences.fa"
            # GFF chromosome names -> FASTA names when they differ only by "Chr" + 2 digits (1 -> Chr01)
            gzip -cdf "$SNPEFF_GFF" | awk -F'\t' -v OFS='\t' '
                NR == FNR { inref[$1] = 1; next }
                function fix(x,  c) { if (!(x in inref) && x ~ /^[0-9]+$/) { c = sprintf("Chr%02d", x); if (c in inref) return c }; return x }
                /^##sequence-region/ { split($0, a, " "); a[2] = fix(a[2]); print a[1], a[2], a[3], a[4]; next }
                /^#/ { print; next }
                { $1 = fix($1); print }' "$REF.fai" - > "$dbdir/genes.gff"
            n=$(awk -F'\t' 'NR==FNR{inref[$1]=1; next} !/^#/ && ($1 in inref){c++} END{print c+0}' "$REF.fai" "$dbdir/genes.gff")
            log "GFF features on reference sequences: $n"
            [[ "$n" -gt 0 ]] || { warn "GFF chromosome names do not match the reference: annotation skipped"; return 0; }
            log "Building SnpEff database $db (a few minutes, done only once)"
            snpEff -Xmx"$SNPEFF_MEM" build "${cfg[@]}" -gff3 -noCheckCds -noCheckProtein -v "$db" \
                > "$LOG_DIR/06_snpeff_build.log" 2>&1 \
                || { warn "SnpEff database build failed - see $LOG_DIR/06_snpeff_build.log (memory? raise SNPEFF_MEM)"; return 0; }
        fi
    else
        db="$SNPEFF_DB"
    fi

    log "Annotating $(bcftools view -H "$in" | wc -l | tr -d ' ') SNPs with database $db"
    bcftools view "$in" \
      | snpEff -Xmx"$SNPEFF_MEM" ann "${cfg[@]}" -stats "$ANN_DIR/snpeff_summary.html" \
               -csvStats "$ANN_DIR/snpeff_summary.csv" "$db" 2> "$LOG_DIR/06_snpeff.log" \
      | bcftools view -Oz -o "$ANN_DIR/annotated_snps.vcf.gz" \
      || { warn "SnpEff annotation failed - see $LOG_DIR/06_snpeff.log"; return 0; }
    bcftools index -f "$ANN_DIR/annotated_snps.vcf.gz"
    rm -f "$ANN_DIR/renamed.vcf.gz"

    # Small tables for the report: effects and impacts of the SNPs
    bcftools query -f '%INFO/ANN\n' "$ANN_DIR/annotated_snps.vcf.gz" | cut -d'|' -f2 | tr '&' '\n' \
        | sort | uniq -c | sort -k1,1nr | awk '{print $2"\t"$1}' > "$ANN_DIR/effects_count.tsv" || true
    bcftools query -f '%INFO/ANN\n' "$ANN_DIR/annotated_snps.vcf.gz" | cut -d'|' -f3 \
        | sort | uniq -c | sort -k1,1nr | awk '{print $2"\t"$1}' > "$ANN_DIR/impact_count.tsv" || true
    log "Most frequent effects:"; head -5 "$ANN_DIR/effects_count.tsv" | sed 's/^/    /'
    log "Annotated VCF: $ANN_DIR/annotated_snps.vcf.gz | report: $ANN_DIR/snpeff_summary.html"
}
run_step 9 "Functional annotation (SnpEff)" step9_snpeff

###############################################################################
# STEP 10 — MultiQC report (FastQC + cutadapt + samtools + bcftools + SnpEff)
#           and a short summary of the run
###############################################################################
step10_report() {
    multiqc -f -o "$QC_DIR/multiqc" "$RESULTS" > "$LOG_DIR/07_multiqc.log" 2>&1 \
        || warn "MultiQC failed (see $LOG_DIR/07_multiqc.log); the results are still valid"
    {
        echo "Pipeline summary - $(date '+%F %T')"
        echo
        echo "Reads assigned to samples : $(awk -F'\t' 'NR>1 && $1!~/unknown/{s+=$2} END{print s}' "$DEMUX_DIR/reads_per_sample.tsv")"
        echo "Unknown reads             : $(awk -F'\t' '$1~/unknown/{print $2}' "$DEMUX_DIR/reads_per_sample.tsv")"
        echo "Reads kept after trimming : $(awk -F'\t' 'NR>1{s+=$3} END{print s}' "$TRIM_DIR/trim_summary.tsv")"
        echo "Mapping rate (all samples): $(awk -F'\t' 'NR>1{t+=$2; m+=$3} END{printf "%.2f %%", (t>0)?100*m/t:0}' "$BAM_DIR/mapping_summary.tsv")"
        echo
        cat "$VCF_DIR/filter_funnel.txt"
        echo
        echo "Main results:"
        echo "  $VCF_DIR/raw_variants.vcf.gz"
        echo "  $VCF_DIR/filtered_snps.vcf.gz"
        echo "  $VCF_DIR/filtered_snps_genotypes.tsv"
        [[ -s "$ANN_DIR/annotated_snps.vcf.gz" ]] && echo "  $ANN_DIR/annotated_snps.vcf.gz"
        echo "  $QC_DIR/multiqc/multiqc_report.html"
        echo "  $MAIN_LOG"
    } > "$RESULTS/SUMMARY.txt"
    cat "$RESULTS/SUMMARY.txt"
}
run_step 10 "MultiQC report and summary" step10_report

CURRENT="finished"
echo; log "Pipeline finished successfully in $SECONDS s."
