#!/bin/bash
# =============================================================================
#  00_prepare_reference.sh  -  build the soybean reference + BWA index
#
#  !! Students: SKIP this step if your instructor gave you a complete
#  !! refgenome/ folder (7 files: .fa .fai .amb .ann .bwt .pac .sa).
#
#  Needs ~6 GB RAM, ~1 GB download and ~1 h of CPU for "bwa index".
#  Source: Ensembl Plants, Glycine max v2.1 (= Williams 82 assembly a2.v1,
#  same sequence as Phytozome "Gmax_275_v2.0"). Chromosomes are renamed
#  1 -> Chr01 ... 20 -> Chr20 to match the Phytozome names. The 1170
#  unplaced scaffolds keep their GenBank names (KZ847133 ...) instead of
#  Phytozome's scaffold_21 ... (same sequences, different labels).
#  Organelle genomes (Mt, Pt), if present, are left out.
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need samtools bwa

URL="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/glycine_max/dna/Glycine_max.Glycine_max_v2.1.dna.toplevel.fa.gz"
mkdir -p "$(dirname "$REF")"
cd "$(dirname "$REF")"
GZ=Glycine_max_v2.1.toplevel.fa.gz

# 1) Download (skip if already there)
if [ ! -s "$GZ" ]; then
    msg "Downloading reference genome from Ensembl Plants ..."
    wget -O "$GZ" "$URL" || curl -L -o "$GZ" "$URL" || die "download failed"
fi

# 2) Rename chromosomes and keep only nuclear sequences
msg "Renaming chromosomes (1 -> Chr01 ...)"
zcat "$GZ" | awk '
    /^>/ { name = substr($1, 2)
           keep = (name !~ /^(Mt|Pt|MT|PT)$/)
           if (name ~ /^[0-9]+$/) name = sprintf("Chr%02d", name)
           if (keep) print ">" name
           next }
    keep { print }' > "$(basename "$REF")"

# 3) Index for samtools / bcftools (.fai)
msg "samtools faidx"
samtools faidx "$(basename "$REF")"
msg "Sequences: $(wc -l < "$(basename "$REF").fai")  (expected 1190: 20 chromosomes + 1170 scaffolds)"
head -3 "$(basename "$REF").fai" | cut -f1,2

# 4) Index for BWA (.amb .ann .bwt .pac .sa) - this is the long step
msg "bwa index (about 1 hour) ..."
bwa index -a bwtsw "$(basename "$REF")" > "$LOG_DIR/00_bwa_index.log" 2>&1 \
    || die "bwa index failed - see $LOG_DIR/00_bwa_index.log (not enough RAM?)"

ls -lh "$(basename "$REF")"*
msg "Reference ready. You can delete $GZ to save space."
