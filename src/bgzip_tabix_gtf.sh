#!/bin/bash

set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <path/to/file.gtf.gz>" >&2
  exit 1
fi

INPUT="$1"

if [[ ! -f "$INPUT" ]]; then
  echo "ERROR: File not found: $INPUT" >&2
  exit 1
fi

DIR="$(cd "$(dirname "$INPUT")" && pwd)"
BASE="$(basename "$INPUT" .gtf.gz)"
OUTPUT="$DIR/${BASE}.gtf.gz"

module load htslib >/dev/null 2>&1 || true

TMPDIR=$(mktemp -d)
trap 'rm -rf "$TMPDIR"' EXIT

# Decompress, sort by chrom/start, and bgzip-compress
# GTF/GFF tabix requires sorted coordinates.
TMP_OUT="$TMPDIR/${BASE}.gtf.gz"
gunzip -c "$INPUT" \
  | LC_ALL=C sort -k1,1 -k4,4n \
  | bgzip -c > "$TMP_OUT"

mv "$TMP_OUT" "$OUTPUT"

# Build tabix index
# Use -p gff for GTF/GFF files
tabix -p gff "$OUTPUT"

echo "Wrote: $OUTPUT"
echo "Indexed: $OUTPUT.tbi"
