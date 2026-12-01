#!/bin/bash
# =============================================================================
#  config.sh  -  ONE place for all paths and parameters of the exercise.
#  Every other script starts with:   source "$(dirname "$0")/config.sh"
#  You normally do NOT need to edit anything else than this file.
# =============================================================================

# Project root = the folder that contains scripts/, data/, refgenome/
# (computed automatically from where this file is, so no /home/... paths)
PROJ="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# ---- Input data -------------------------------------------------------------
RAW_FASTQ="$PROJ/data/FC20150701_1.fq.gz"      # pooled (multiplexed) Ion Torrent reads
BARCODES="$PROJ/data/FC20150701_1_barcodes.txt" # barcode <TAB/space> output-file-name

# ---- Reference genome (soybean Williams 82, assembly Wm82.a2.v1) -------------
REF="$PROJ/refgenome/Gmax_275_v2.0.fa"
# BWA needs 5 index files next to the FASTA:  .amb .ann .bwt .pac .sa
# samtools/bcftools need the FASTA itself + .fai

# ---- Output folders (created automatically) ----------------------------------
DEMUX_DIR="$PROJ/results/01_demux"
TRIM_DIR="$PROJ/results/02_trimmed"
BAM_DIR="$PROJ/results/03_bam"
VCF_DIR="$PROJ/results/04_vcf"
LOG_DIR="$PROJ/results/logs"

# ---- Parameters ----------------------------------------------------------------
THREADS=4                 # CPU threads; lower it (e.g. 2) on a small laptop
PHRED_INPUT=64            # quality encoding of the raw reads: FastQC says "Illumina 1.5"
                          # = Phred+64. Step 2 converts to the standard Phred+33.
                          # Set to 33 for data that are already Phred+33.
ADAPTER=AGATCGGAAGAGC     # 3' adapter found at the end of the reads
MIN_LEN=50                # discard reads shorter than this after trimming
QUAL_TRIM=20              # trim low-quality 3' bases (Phred < 20)
MAPQ_MIN=20               # minimum mapping quality used for variant calling
BASEQ_MIN=20              # minimum base quality used for variant calling
PLATFORM=IONTORRENT       # sequencing platform written in the BAM read group

# Filtering of the final SNP set (step 05)
# (this teaching dataset is VERY small: ~2,000 reads per sample, so missing data
#  are high; with a real GBS run you would use e.g. MAX_MISSING=0.5, MIN_MAF=0.05)
MIN_QUAL=30               # minimum variant QUAL
MIN_DP=10                 # minimum total depth (all samples) at the site
MAX_MISSING=0.8           # keep SNPs genotyped in >= 20 % of samples
MIN_MAF=0                 # minor allele frequency (0 = no MAF filter; try 0.05)

# ---- Extra steps run by main.sh ------------------------------------------------
# Reference download (00_download_reference.sh): the 7 reference files are too big
# for Git, so they are attached to this GitHub release of the repository
REF_RELEASE_TAG="reference-genome-v1"
# QC reports (fastqc.sh, 07_report.sh)
QC_DIR="$PROJ/results/qc"
# BAM post-processing (03b_clean_bam.sh)
CLEAN_FLAGS=0x104                              # remove unmapped (0x4) + secondary (0x100) alignments
REMOVE_DUPLICATES=${REMOVE_DUPLICATES:-0}      # 1 = remove PCR duplicates (bash main.sh --rmdup); keep 0 for GBS
# Functional annotation (06_annotate_snpeff.sh): first GFF3 found in annotation/
ANN_DIR="$PROJ/results/05_annotation"
GFF=""
for f in "$PROJ"/annotation/*.gff3.gz "$PROJ"/annotation/*.gff3 "$PROJ"/annotation/*.gff.gz "$PROJ"/annotation/*.gff; do
    if [ -s "$f" ]; then GFF="$f"; break; fi
done
SNPEFF_MEM=6g                                  # Java memory for SnpEff (use 4g on a small laptop)

# ---- Make sure cutadapt installed with "pip install --user" is found ------------
export PATH="$HOME/.local/bin:$PATH"

# ---- Small helper functions ----------------------------------------------------
mkdir -p "$LOG_DIR"
msg()  { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die()  { printf '[ERROR] %s\n' "$*" >&2; exit 1; }
need() { for t in "$@"; do command -v "$t" >/dev/null 2>&1 || die "'$t' not found. Did you run: conda activate varcall ?"; done; }
