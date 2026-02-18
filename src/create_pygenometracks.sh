#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

module load bedtools2/2.30.0

TRACKS_INI="$SCRIPT_DIR/tracks.ini"
OUTPUT_DIR="$SCRIPT_DIR/../results/pyGenomeTracks"
GTF_INPUT="$SCRIPT_DIR/../data/hg38.knownGene.gtf.gz"
REGIONS_BED="$SCRIPT_DIR/../data/genes_of_interest.bed"

mkdir -p "$OUTPUT_DIR"

while read -r chrom start end _; do
  [[ -z "$chrom" ]] && continue
  [[ "$chrom" =~ ^# ]] && continue

  REGION_BED=$(mktemp)
  echo -e "${chrom}\t${start}\t${end}" > "$REGION_BED"

  SUBSET_GTF="$OUTPUT_DIR/hg38.knownGene.${chrom}_${start}_${end}.gtf"
  gunzip -c "$GTF_INPUT" \
    | bedtools intersect -a stdin -b "$REGION_BED" -wa \
    > "$SUBSET_GTF"

  TRANSCRIPTS_COUNT=$(awk '$3=="transcript" {c++} END{print c+0}' "$SUBSET_GTF")
  if [[ "$TRANSCRIPTS_COUNT" -lt 6 ]]; then
    GENE_ROWS=6
  elif [[ "$TRANSCRIPTS_COUNT" -gt 20 ]]; then
    GENE_ROWS=20
  else
    GENE_ROWS="$TRANSCRIPTS_COUNT"
  fi

  if [[ "$TRANSCRIPTS_COUNT" -gt 12 ]]; then
    GTF_LABELS_FLAG=""
    GTF_FONTSIZE=8
  else
    GTF_LABELS_FLAG="--gtf-labels"
    GTF_FONTSIZE=10
  fi

  PLOT_HEIGHT=$(python - <<PY
rows = int("$GENE_ROWS")
height = 12 + rows * 0.45
print(f"{height:.2f}")
PY
)

  python "$SCRIPT_DIR/generate_tracks_ini.py" \
    --macs2-dir "$SCRIPT_DIR/../output/macs2" \
    --gtf "$SUBSET_GTF" \
    --output "$TRACKS_INI" \
    --bigwig-height 0.9 \
    --gtf-height 3.4 \
    --gene-rows "$GENE_ROWS" \
    --gtf-fontsize "$GTF_FONTSIZE" \
    $GTF_LABELS_FLAG

  pyGenomeTracks \
    --tracks "$TRACKS_INI" \
    --BED "$REGION_BED" \
    --outFileName "$OUTPUT_DIR/${chrom}_${start}_${end}.png" \
    --width 20 \
    --fontSize 9 \
    --dpi 200 \
    --trackLabelFraction 0.25 \
    --height "$PLOT_HEIGHT"

  rm -f "$REGION_BED"
done < "$REGIONS_BED"

module unload bedtools2/2.30.0