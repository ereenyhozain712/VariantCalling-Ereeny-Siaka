#!/bin/bash
# =============================================================================
#  00_download_reference.sh  -  get the reference genome + BWA index (7 files)
#
#  The 7 files (.fa .fa.fai .fa.amb .fa.ann .fa.bwt .fa.pac .fa.sa, 2.7 GB) are
#  too big for Git (GitHub limit: 100 MB per file), so they are attached to the
#  GitHub release REF_RELEASE_TAG of this repository. This script downloads the
#  missing ones into refgenome/. Files already present are not downloaded again.
#  (Backup if the release is not available: 00_prepare_reference.sh rebuilds
#   the reference from Ensembl, ~1 h.)
# =============================================================================
set -euo pipefail
source "$(dirname "$0")/config.sh"
need curl

DEST="$(dirname "$REF")"; BASE="$(basename "$REF")"
mkdir -p "$DEST"

# ---- 1. Which files are missing? ---------------------------------------------
missing=()
for ext in "" .fai .amb .ann .bwt .pac .sa; do
    [ -s "$REF$ext" ] || missing+=("$BASE$ext")
done
if [ ${#missing[@]} -eq 0 ]; then
    msg "Reference complete (7 files): $REF"
    exit 0
fi

# ---- 2. Address of this repository on GitHub (from "git clone") ---------------
url="$(git -C "$PROJ" remote get-url origin 2>/dev/null || true)"
REPO="$(echo "$url" | sed -E 's#^(https://([^@/]+@)?github\.com/|git@github\.com:)##; s#/$##; s#\.git$##')"
[[ "$REPO" =~ ^[^/]+/[^/]+$ ]] \
    || die "Cannot find the GitHub repository (was the folder cloned with git?). Download the 7 files from the Releases page into $DEST/"

# ---- 3. Download the missing files ---------------------------------------------
msg "Downloading ${#missing[@]} reference file(s) from https://github.com/$REPO/releases/tag/$REF_RELEASE_TAG"
for f in "${missing[@]}"; do
    msg "  $f ..."
    curl -fL --retry 3 -sS -o "$DEST/$f.part" \
         "https://github.com/$REPO/releases/download/$REF_RELEASE_TAG/$f" 2>> "$LOG_DIR/00_download_reference.log" \
        || die "Download of $f failed (repository private? no internet?) - see $LOG_DIR/00_download_reference.log"
    mv "$DEST/$f.part" "$DEST/$f"            # .part = unfinished download, renamed only when complete
done

# ---- 4. Final check --------------------------------------------------------------
for ext in "" .fai .amb .ann .bwt .pac .sa; do
    [ -s "$REF$ext" ] || die "Missing reference file: $REF$ext"
done
msg "Reference ready:"
ls -lh "$REF"*
