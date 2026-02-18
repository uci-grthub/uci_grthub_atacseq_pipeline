#!/usr/bin/env python3
"""Create BED files for GTF features and TSS/promoter windows."""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path


ATTR_RE = re.compile(r"\s*([^\s]+)\s+\"([^\"]+)\";")


def parse_attrs(attr_field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for match in ATTR_RE.finditer(attr_field):
        attrs[match.group(1)] = match.group(2)
    return attrs


def open_gtf(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("r")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Generate BED files from a GTF.")
    parser.add_argument("--gtf", required=True, help="Path to GTF (optionally gzipped)")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--promoter-window", type=int, default=1000, help="Promoter window in bp")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    gtf_path = Path(args.gtf)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    transcripts = (outdir / "transcripts.bed").open("w")
    exons = (outdir / "exons.bed").open("w")
    utr5 = (outdir / "five_prime_utr.bed").open("w")
    utr3 = (outdir / "three_prime_utr.bed").open("w")
    utr = (outdir / "utr.bed").open("w")
    noncoding = (outdir / "noncoding_transcripts.bed").open("w")
    tss = (outdir / "tss_1bp.bed").open("w")
    promoter = (outdir / f"promoter_{args.promoter_window}bp.bed").open("w")

    with open_gtf(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attrs = parts
            start_i = int(start) - 1
            end_i = int(end)

            attr_map = parse_attrs(attrs)
            gene_name = attr_map.get("gene_name") or attr_map.get("gene_id") or "unknown"
            gene_type = attr_map.get("gene_biotype") or attr_map.get("gene_type")

            if feature == "transcript":
                transcripts.write(f"{chrom}\t{start_i}\t{end_i}\t{gene_name}\n")
                if gene_type and gene_type != "protein_coding":
                    noncoding.write(f"{chrom}\t{start_i}\t{end_i}\t{gene_name}\n")

                tss_pos = start_i if strand == "+" else end_i - 1
                tss.write(f"{chrom}\t{tss_pos}\t{tss_pos + 1}\t{gene_name}\n")

                prom_start = max(0, tss_pos - args.promoter_window)
                prom_end = tss_pos + args.promoter_window
                promoter.write(f"{chrom}\t{prom_start}\t{prom_end}\t{gene_name}\n")

            if feature == "exon":
                exons.write(f"{chrom}\t{start_i}\t{end_i}\t{gene_name}\n")

            if feature.lower() in {"five_prime_utr", "5utr", "five_prime_utr"}:
                utr5.write(f"{chrom}\t{start_i}\t{end_i}\t{gene_name}\n")

            if feature.lower() in {"three_prime_utr", "3utr", "three_prime_utr"}:
                utr3.write(f"{chrom}\t{start_i}\t{end_i}\t{gene_name}\n")

            if feature == "UTR":
                utr.write(f"{chrom}\t{start_i}\t{end_i}\t{gene_name}\n")

    for fh in (transcripts, exons, utr5, utr3, utr, noncoding, tss, promoter):
        fh.close()


if __name__ == "__main__":
    main()
